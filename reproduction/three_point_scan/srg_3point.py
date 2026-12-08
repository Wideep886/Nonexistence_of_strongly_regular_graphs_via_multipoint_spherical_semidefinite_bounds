#!/usr/bin/env python3
"""Exact SRG three-point scan, with transactional restart (macOS/Linux, Python 3.8+).

Run:     python3 srg_3point.py
Resume:  run the same command in the same output directory.
Inspect: python3 srg_3point.py --status

The default interval is 10001..100000. SQLite is authoritative. summary.json and
findings.csv are written on normal exit or Ctrl+C. A pass certifies the SRG
pair/triple distribution at objective v. A violation identifies a violated
necessary condition for that fixed distribution; an unresolved tail has a
separate status. The unrestricted spherical optimum is not computed.
"""
import argparse
from collections import Counter
from contextlib import contextmanager, closing
import csv
import fcntl
from functools import lru_cache
from itertools import islice
import json
import os
from pathlib import Path
import sqlite3
import sys
import time
from math import isqrt

VERSION = 'canonical-three-point-v1'
ENUM_BATCH = 256
VERIFY_BATCH = 32

from fractions import Fraction
from math import comb, gcd


def _srg_record(theta, dimension, status, detail, tail_degree=None):
    return dict(theta=theta, dimension=dimension, status=status,
                tail_degree=tail_degree, detail=detail)


def _srg_moment_dominates(power, num, den, first_den, order):
    """Compare (order-1) E[(rho+(1-rho)Z^2)^power] < 1 exactly.

    rho=num/den bounds the squares of all relevant ambient and projected
    inner products. first_den=n-2 is the coordinate-moment denominator
    in the lower dimensional projected sphere.
    """
    full_den = 1
    for i in range(power):
        full_den *= first_den + 2*i
    total = 0
    odd_product = 1
    partial_den = 1
    for i in range(power + 1):
        total += (comb(power, i) * num**(power-i) * (den-num)**i
                  * odd_product * (full_den//partial_den))
        partial_den *= first_den + 2*i
        odd_product *= 2*i + 1
    return (order-1)*total < den**power * full_den


def _srg_integral_embedding(v, k, lam, mu, n, theta, max_power=64):
    def result(status, detail, tail=None):
        return _srg_record(theta, n, status, detail, tail)

    if n < 3 or k <= 0 or v-1-k <= 0:
        return result("unresolved", "The projected test requires n>=3 and two nonempty shells.")
    x, y = v-1-k, k
    a = Fraction(-1-theta, x)
    b = Fraction(theta, y)
    if not (-1 < a < 1 and -1 < b < 1) or a == b:
        return result("unresolved", "The shell labels must be distinct and strictly between -1 and 1.")
    A, B, C, D = x*(v-2*k+mu-2), x*(k-mu), x*mu, y*lam
    for label, count in zip(("aaa", "aab", "abb", "bbb"), (A,B,C,D)):
        if count < 0:
            return result("violation", "negative count for {}: {}".format(label, count))
    if A+B != x*(x-1) or B+C != x*y or C+D != y*(y-1):
        return result("unresolved", "The input fails the common-neighbor double-counting identities.")
    # These identities give H=pp^T in the degree-zero block.
    L = a.denominator*b.denominator//gcd(a.denominator, b.denominator)
    u_a, u_b = int(L*a), int(L*b)
    L2 = L*L
    Ra, Rb = L2-u_a*u_a, L2-u_b*u_b
    positions = ((u_a,u_a,u_a,A,"aaa"), (u_a,u_a,u_b,B,"aab"),
                 (u_a,u_b,u_a,B,"aba"), (u_a,u_b,u_b,C,"abb"),
                 (u_b,u_b,u_a,C,"bba"), (u_b,u_b,u_b,D,"bbb"))

    # z = L^2(t-uv), H = L^4(1-u^2)(1-v^2). For positive
    # triangle mass Gram feasibility requires z^2 <= H.
    max_num, max_den = max(u_a*u_a, u_b*u_b), L2
    projected_z = []
    projected_H = []
    for u, w, t, count, label in positions:
        z = L*t-u*w
        H = (L2-u*u)*(L2-w*w)
        projected_z.append(z)
        projected_H.append(H)
        if count:
            if z*z > H:
                return result("violation", "triangle {} has negative scaled Gram determinant {}".format(label,H-z*z))
            if z*z*max_den > max_num*H:
                max_num, max_den = z*z, H
    common = gcd(max_num, max_den)
    max_num //= common
    max_den //= common
    tail = None
    if max_num < max_den:
        for power in range(1, max_power+1):
            if _srg_moment_dominates(power, max_num, max_den, n-2, v):
                tail = 2*power
                break

    # Within each block, its entries have a common positive scale:
    # L^j (d-1)_{j-1} for the ambient values and L^{2j} (d-1)_{j-1}
    # for the projected values; (z)_h denotes a rising factorial.
    arguments = [u_a,u_b] + projected_z
    radial_products = [L2,L2] + projected_H
    previous = [1]*8
    current = arguments[:]
    constant_ambient = L
    diagonal_a, diagonal_b = x*Ra, y*Rb
    stop = tail if tail is not None else 2*max_power+1
    for j in range(1,stop):
        ambient_a,ambient_b,q_aaa,q_aab,q_aba,q_abb,q_bba,q_bbb = current
        ambient = constant_ambient + x*ambient_a + y*ambient_b
        aa = diagonal_a + A*q_aaa + B*q_aab
        ab = B*q_aba + C*q_abb
        bb = diagonal_b + C*q_bba + D*q_bbb
        for name, value in (("ambient scalar",ambient), ("root aa",aa),
                            ("root bb",bb), ("root determinant",aa*bb-ab*ab)):
            if value < 0:
                return result("violation", "degree {}: {} has scaled numerator {}".format(j,name, value if value.bit_length()<3000 else hex(value)))

        # (d+j-2) G_{j+1} = (2j+d-2) z G_j - j H G_{j-1}.
        ambient_factor = n+j-2
        root_factor = n+j-3
        ambient_prev = 1 if j == 1 else ambient_factor-1
        root_prev = 1 if j == 1 else root_factor-1
        next_values = []
        for i in range(8):
            d = n if i < 2 else n-1
            prev_factor = ambient_prev if i < 2 else root_prev
            val = ((2*j+d-2)*arguments[i]*current[i]
                   - j*prev_factor*radial_products[i]*previous[i])
            next_values.append(val)
        previous, current = current, next_values
        constant_ambient *= L*ambient_factor
        diagonal_a *= Ra*root_factor
        diagonal_b *= Rb*root_factor

    if tail is None:
        return result("unresolved", "finite tests through degree {} pass; Laplace tail did not close".format(stop-1))
    return result("pass", "integer recurrence and exact Laplace moment", tail)


def _srg_conference(v,k,lam,mu):
    n = (v-1)//2
    labels = ("(-1+sqrt({}))/2".format(v), "(-1-sqrt({}))/2".format(v))
    def both(status, detail, tail=None):
        return [_srg_record(label,n,status,detail,tail) for label in labels]

    if (v%4 != 1 or 2*k != v-1 or 2*lam != k-2 or 2*mu != k
            or (lam-mu)**2+4*(k-mu) != v):
        return [_srg_record(None,None,"unresolved",
                            "irrational eigenvalues outside the checked conference formulas")]
    # The shells swap under conjugation. Put a=-1/(sqrt(v)-1),
    # b=1/(sqrt(v)+1), x=y=n. Then T0=T3=n(n-2)/2, T1=T2=n^2/2.
    # Substitution gives H=pp^T, E1=E2=0, M1=0 and
    # M2=c[[1,-1],[-1,1]], c=n^2(1-a)(1-b)(1+a+b+nab)/(n-2).
    # Its last parenthesis equals (v-5)/(2(v-1)).
    if n <= 2 or v <= 5:
        return both("unresolved", "conference dimension outside the degree-two identity")
    # Every nonrepeated ambient or projected inner product has square
    # <=rho=1/(sqrt(v)-2)^2<2/v when v>=49. Laplace coordinates Z
    # then have E Z^2<=1/(n-2)<3/v and E Z^4<27/v^2.
    # For Y=rho+(1-rho)Z^2 this yields E Y<5/v, E Y^2<43/v^2.
    # For j>=3, |G_j| <= sqrt(E Y E Y^2) < 1/(v-1) by the next test.
    if v < 49 or v >= 3*(n-2) or 215*(v-1)**2 >= v**3:
        return both("unresolved", "conference Laplace estimates do not certify this order")
    return both("pass", "conference identities and uniform cubic-moment tail",3)


def check_case(v, k, lam, mu):
    """Return one record per restricted eigenvalue of an SRG parameter set."""
    delta = (lam-mu)**2 + 4*(k-mu)
    if delta <= 0:
        return [_srg_record(None,None,"unresolved","nonpositive restricted discriminant")]
    gap = isqrt(delta)
    if gap*gap != delta:
        return _srg_conference(v,k,lam,mu)
    if (lam-mu+gap)%2:
        return [_srg_record(None,None,"unresolved","nonintegral rational restricted eigenvalues")]
    r = (lam-mu+gap)//2
    s = r-gap
    if (-k-s*(v-1))%gap:
        return [_srg_record(None,None,"unresolved","inconsistent eigenvalue multiplicities")]
    f = (-k-s*(v-1))//gap
    return [_srg_integral_embedding(v,k,lam,mu,f,r),
            _srg_integral_embedding(v,k,lam,mu,v-1-f,s)]


@lru_cache(maxsize=32768)
def prime_factors(value):
    factors = Counter()
    prime = 2
    while prime * prime <= value:
        while value % prime == 0:
            factors[prime] += 1
            value //= prime
        prime = 3 if prime == 2 else prime + 2
    if value > 1:
        factors[value] += 1
    return factors


def all_divisors(factors):
    result = [1]
    for prime, exponent in factors.items():
        result = [d * prime**power for d in result for power in range(exponent + 1)]
    return result


def batches(iterator, size):
    iterator = iter(iterator)
    while True:
        group = list(islice(iterator, size))
        if not group:
            return
        yield group


def eigenvalue_pairs(high):
    # k=r*m+mu <= (v-1)/2 for our complement representative.
    # v=1+rm+q+mu+rm*q/mu with q=(r+1)(m-1).
    for m in range(2, high // 2 + 1):
        for r in range(1, (high-1)//(2*m) + 1):
            rm, q = r*m, (r+1)*(m-1)
            minimum = 1 + rm + q + 2*isqrt(rm*q)
            if minimum > high:
                if r == 1:
                    return
                break
            yield r, m


def integral_candidates(group, low, high):
    for r, m in group:
        q = (r+1)*(m-1)
        prod = r*m*q
        factors = prime_factors(r)+prime_factors(m)+prime_factors(r+1)+prime_factors(m-1)
        for mu in all_divisors(factors):
            if mu > q:  # Equivalent to k > v-1-k.
                continue
            k = r*m+mu
            v = 1+k+q+prod//mu
            if not low <= v <= high:
                continue
            lam = mu+r-m
            x = v-1-k
            other_lam = v-2-2*k+mu
            other_mu = v-2*k+lam
            if not (0 <= lam < k-1 and 0 <= other_lam < x-1 and 0 < other_mu < x):
                continue
            if (k,lam,mu) > (x,other_lam,other_mu):
                continue
            f, remainder = divmod(m*(v-1)-k, r+m)
            g = v-1-f
            if remainder or min(f,g) < 2:
                continue
            krein = ((r+1)*(k+r-2*r*m) <= (k+r)*(1-m)**2 and
                     (1-m)*(k-m-2*r*m) <= (k-m)*(r+1)**2)
            absolute = 2*v <= min(f*(f+3),g*(g+3))
            yield v,k,lam,mu,krein,absolute


def conference_candidates(group):
    for v in group:
        # Square orders have integral spectrum and were handled above.
        if isqrt(v)**2 != v:
            k = (v-1)//2
            # In our range k>=650; the conference Krein and absolute tests hold.
            yield v,k,(v-5)//4,(v-1)//4,True,True


def enumeration_jobs(low, high):
    for group in batches(eigenvalue_pairs(high), ENUM_BATCH):
        yield integral_candidates(group,low,high)
    for orders in batches(range(low+(1-low)%4,high+1,4), ENUM_BATCH):
        yield conference_candidates(orders)


def counting_conditions(v,k,lam,mu):
    x = v-1-k
    if k*(k-1-lam) != x*mu:
        raise ArithmeticError('SRG parameter identity does not hold')
    a,b,c,d = x*(v-2*k+mu-2), x*(k-mu), x*mu, k*lam
    return (min(a,b,c,d) >= 0 and
            all(count % 2 == 0 for count in (v*k,v*x,a,b,c,d)) and
            v*a%6 == 0 and v*d%6 == 0 and v*b%2 == 0 and v*c%2 == 0)


@contextmanager
def writer_lock(directory):
    # The OS releases flock on Ctrl+C, SIGKILL, reboot, or normal exit.
    with (directory/'writer.lock').open('a') as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit('A scan is already writing here. Use --status to inspect it.')
        yield


def initialize(db, low, high):
    db.execute('PRAGMA journal_mode=WAL')
    db.execute('PRAGMA synchronous=FULL')
    db.executescript("""
        CREATE TABLE IF NOT EXISTS config(
            singleton INTEGER PRIMARY KEY CHECK(singleton=1), version TEXT, low INTEGER,
            high INTEGER, jobs_done INTEGER DEFAULT 0, enumerated INTEGER DEFAULT 0);
        CREATE TABLE IF NOT EXISTS cases(
            id INTEGER PRIMARY KEY, v INTEGER, k INTEGER, lam INTEGER, mu INTEGER,
            counting_ok INTEGER, krein_ok INTEGER, absolute_ok INTEGER,
            state TEXT NOT NULL, embeddings TEXT,
            UNIQUE(v,k,lam,mu));
        CREATE INDEX IF NOT EXISTS work_queue ON cases(state,id);
    """)
    with db:
        db.execute('INSERT OR IGNORE INTO config(singleton,version,low,high) VALUES(1,?,?,?)',
                   (VERSION,low,high))
    identity = db.execute('SELECT version,low,high FROM config').fetchone()
    if identity != (VERSION,low,high):
        raise SystemExit('Checkpoint belongs to another range or checker version. Use its original options or a different --out.')


def enumerate_into(db, low, high):
    done, complete = db.execute('SELECT jobs_done,enumerated FROM config').fetchone()
    if complete:
        return
    print(f'Enumerating v={low}..{high}; {done} earlier batches committed.', flush=True)
    last_print = time.monotonic()
    for j, candidates in enumerate(enumeration_jobs(low,high), 1):
        if j <= done:
            continue
        with db:
            for v,k,lam,mu,krein,absolute in candidates:
                counting = counting_conditions(v,k,lam,mu)
                state = 'pending' if counting and krein and absolute else 'filtered'
                db.execute('INSERT INTO cases(v,k,lam,mu,counting_ok,krein_ok,absolute_ok,state) VALUES(?,?,?,?,?,?,?,?)',
                           (v,k,lam,mu,counting,krein,absolute,state))
            db.execute('UPDATE config SET jobs_done=?',(j,))
        if time.monotonic()-last_print >= 5:
            print(f'Enumeration checkpoint {j} committed.',flush=True)
            last_print = time.monotonic()
    with db:
        db.execute('UPDATE config SET enumerated=1')


def summarize(db):
    low,high,jobs,enum_done = db.execute('SELECT low,high,jobs_done,enumerated FROM config').fetchone()
    counts = dict(db.execute('SELECT state,count(*) FROM cases GROUP BY state'))
    qualified = sum(n for state,n in counts.items() if state != 'filtered')
    return dict(range=[low,high], checker=VERSION, enumeration_complete=bool(enum_done),
                enumeration_batches_committed=jobs, scanned_base_classes=sum(counts.values()),
                screened_classes=qualified, pending=counts.get('pending',0),
                passed=counts.get('pass',0), violations=counts.get('violation',0),
                unresolved=counts.get('unresolved',0), complete=bool(enum_done and not counts.get('pending')))


def save_report(db, directory):
    summary = summarize(db)
    dest = directory/'findings.csv'
    with dest.with_suffix('.csv.tmp').open('w',newline='',encoding='utf-8') as handle:
        writer = csv.writer(handle)
        writer.writerow(('v','k','lambda','mu','theta','dimension','status','tail_degree','detail'))
        for v,k,lam,mu,payload in db.execute(
                "SELECT v,k,lam,mu,embeddings FROM cases WHERE state IN ('violation','unresolved') ORDER BY v,k,lam,mu"):
            for e in json.loads(payload):
                if e['status'] != 'pass':
                    writer.writerow([v,k,lam,mu]+[e[field] for field in ('theta','dimension','status','tail_degree','detail')])
    os.replace(dest.with_suffix('.csv.tmp'),dest)
    path = directory/'summary.json'
    path.with_suffix('.json.tmp').write_text(json.dumps(summary,indent=2)+'\n',encoding='utf-8')
    os.replace(path.with_suffix('.json.tmp'),path)
    return summary


def verify(db):
    summary = summarize(db)
    total = summary['screened_classes']
    finished = total-summary['pending']
    print(f'Verification: {finished:,}/{total:,} complement classes committed.',flush=True)
    last_print = time.monotonic()
    while True:
        group = db.execute("SELECT id,v,k,lam,mu FROM cases WHERE state='pending' ORDER BY id LIMIT ?",
                           (VERIFY_BATCH,)).fetchall()
        if not group:
            return
        for case_id,v,k,lam,mu in group:
            evidence = check_case(v,k,lam,mu)
            states = {entry['status'] for entry in evidence}
            if not states or states-{'pass','violation','unresolved'}:
                raise ValueError(f'Unexpected witness result for {(v,k,lam,mu)}')
            state = ('violation' if 'violation' in states else
                     'unresolved' if 'unresolved' in states else 'pass')
            db.execute('UPDATE cases SET embeddings=?,state=? WHERE id=?',
                       (json.dumps(evidence,separators=(',',':')),state,case_id))
            if state != 'pass':
                db.commit()
                print(f'{state}: {(v,k,lam,mu)}  {evidence}',flush=True)
        db.commit()
        finished += len(group)
        if time.monotonic()-last_print >= 5:
            print(f'Verified {finished:,}/{total:,} ({100*finished/total:.1f}%).',flush=True)
            last_print = time.monotonic()


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--lo',type=int,default=10001)
    parser.add_argument('--hi',type=int,default=100000)
    parser.add_argument('--out',type=Path,help='Checkpoint directory; defaults to srg_LO_HI beside this script')
    parser.add_argument('--status',action='store_true',help='Read current progress from SQLite without starting a scan')
    args = parser.parse_args()
    if args.lo < 1301 or args.hi < args.lo:
        parser.error('select 1301 <= lo <= hi (the earlier small-order cases use a separate checker)')
    directory = (args.out or Path(__file__).resolve().parent/f'srg_{args.lo}_{args.hi}').resolve()
    path = directory/'checkpoint.sqlite3'
    if args.status:
        if not path.is_file():
            raise SystemExit(f'No checkpoint at {path}')
        with closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as db:
            db.execute('BEGIN')
            summary = summarize(db)
            if summary['range'] != [args.lo,args.hi]:
                parser.error('range differs from saved checkpoint; pass its --lo and --hi')
            print(json.dumps(summary,indent=2))
        return 0
    directory.mkdir(parents=True,exist_ok=True)
    with writer_lock(directory), closing(sqlite3.connect(path,timeout=30)) as db:
        initialize(db,args.lo,args.hi)
        print(f'Checkpoint: {path}',flush=True)
        try:
            enumerate_into(db,args.lo,args.hi)
            verify(db)
        except KeyboardInterrupt:
            # An enumeration batch may be incomplete. Never publish its partial rows.
            db.rollback()
            print('Stopped. Run the same command to resume.',flush=True)
            print(json.dumps(save_report(db,directory),indent=2))
            return 130
        print(json.dumps(save_report(db,directory),indent=2))
        print(f'Report: {directory/"summary.json"}\nFindings: {directory/"findings.csv"}')
    return 0


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that internal checks stay enabled.')
    sys.exit(main())
