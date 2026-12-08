#!/usr/bin/env python3
"""Replay exact spherical SDP witnesses for the Brouwer table in Appendix B.

--index checks the correspondence of every CSV row, embedding, objective and
archive member. --case and --all additionally verify the mathematical
certificates, including every matrix and every configuration inequality.
"""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import lru_cache
import gzip
import json
from math import floor
from pathlib import Path
from zipfile import ZipFile

from embedding import decode_number, embeddings
from ly_nf import verify

TABLE = Path(__file__).resolve().parents[1] / 'reproduction'
WITNESSES = TABLE / 'brouwer_witnesses'
LEVELS = range(2, 7)


def shard_name(v):
    first = ((v - 1) // 100) * 100 + 1
    return f'v{first:04d}_{first+99:04d}.zip'


@lru_cache(maxsize=13)
def archive(v_group):
    return ZipFile(WITNESSES / v_group)


def parameters(row):
    return tuple(int(row[key]) for key in ('v', 'k', 'lambda', 'mu'))


def classical_tests(row):
    v, k, _, _ = params = parameters(row)
    options = embeddings(params)
    r, s = (decode_number(options[0][name]) for name in ('r', 's'))
    krein = ((r+1)*(k+r+2*r*s) <= (k+r)*(s+1)**2
             and (s+1)*(k+s+2*r*s) <= (k+s)*(r+1)**2)
    absolute = all(2*v <= e['n']*(e['n']+3) for e in options)
    return krein and absolute


def print_counts(rows):
    passed = [r for r in rows if classical_tests(r)]
    groups = [('Nonexistent', [r for r in rows if r['catalog_status'] == '-']),
              ('All rows', rows), ('Krein and both absolute bounds', passed)]
    print('group: rows, excluded rows, classes, excluded classes')
    for label, group in groups:
        excluded = [r for r in group if int(r['h6_bound']) < int(r['v'])]
        class_count = len({r['class_id'] for r in group})
        excluded_count = len({r['class_id'] for r in excluded})
        print(f'{label}: {len(group)}, {len(excluded)}, {class_count}, {excluded_count}')
    for h in LEVELS:
        count = sum(int(r[f'h{h}_bound']) < int(r['v']) for r in rows)
        print(f'h={h}: {count} excluded rows')
    for r in passed:
        if r['is_complement'] == 'false' and int(r['h6_bound']) < int(r['v']):
            print(f"{parameters(r)}: six-point bound {r['h6_bound']}")


def verify_embedding(row):
    v, k, lam, mu = params = parameters(row)
    complement = (v, v - 1 - k, v - 2*k + mu - 2, v - 2*k + lam)
    if row['is_complement'] not in ('true', 'false'):
        raise ValueError(f'Invalid complement flag for {params}')
    representative = complement if row['is_complement'] == 'true' else params
    if row['class_id'] != 'v{}_k{}_l{}_m{}'.format(*representative):
        raise ValueError(f'Wrong complement class for {params}')
    for e in embeddings(params):
        if (e['eigenspace'] == row['eigenspace'] and e['eigenvalue'] == row['eigenvalue']
            and e['multiplicity'] == int(row['eigenvalue_multiplicity'])
            and (e['n'], e['a'], e['b']) == (int(row['n']), row['a'], row['b'])):
            return
    raise ValueError(f'Embedding does not follow from the SRG parameters {params}')


def table_index(rows, levels):
    table = {}
    for row in rows:
        verify_embedding(row)
        name = shard_name(int(row['v']))
        for h in levels:
            member = f"{row['class_id']}/h{h}.json.gz"
            key = name, member
            alpha = decode_number(row[f'h{h}_alpha'])
            bound = int(row[f'h{h}_bound'])
            if (floor(alpha) != bound or row[f'h{h}_status'] != 'certified'
                    or int(row['degree']) != 5):
                raise ValueError(f'Inconsistent degree, bound or status for {member}')
            expected = (int(row['n']), row['a'], row['b'], h, 5, str(alpha), bound)
            if table.setdefault(key, expected) != expected:
                raise ValueError(f'Complementary rows disagree about {member}')
    return table


def replay(key, expected, check_inequalities):
    name, member = key
    cert = json.loads(gzip.decompress(archive(name).read(member)))
    values = tuple(cert[k] for k in ('n', 'a', 'b', 'h', 'd')) + (str(decode_number(cert['alpha'])),)
    if values != expected[:-1]:
        raise ValueError(f'Table and witness disagree on (n,a,b,h,d,alpha) for {member}')
    if check_inequalities:
        verdict = verify(cert, target=expected[-1])
        if verdict['bound'] != expected[-1]:
            raise ValueError(f"Certified bound differs from the table for {member}")
    return member


def replay_job(item):
    key, expected = item
    return replay(key, expected, True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--index', action='store_true', help='verify all archive and table metadata')
    mode.add_argument('--summary', action='store_true', help='reconstruct Appendix B counts and classical conditions')
    mode.add_argument('--all', action='store_true', help='verify every complement class')
    mode.add_argument('--case', type=int, nargs=4, metavar=('V','K','LAMBDA','MU'))
    parser.add_argument('--level', choices=LEVELS, type=int, help='restrict mathematical replay to one point level')
    parser.add_argument('--workers', type=int, default=1, help='worker processes for a full exact replay')
    args = parser.parse_args()
    if args.workers < 1 or (args.workers != 1 and not args.all):
        parser.error('--workers requires --all and a positive worker count')
    if args.level is not None and (args.index or args.summary):
        parser.error('--index and --summary cover all five levels')
    with (TABLE/'brouwer_h2_h6.csv').open(newline='', encoding='utf-8') as src:
        rows = list(csv.DictReader(src))
    if len(rows) != 3265 or len(set(map(parameters, rows))) != 3265 or len({r['class_id'] for r in rows}) != 1730:
        raise ValueError('Unexpected size or duplicate parameters in the 28 November 2026 table')
    if args.summary:
        print_counts(rows)
        return
    if args.index:
        with gzip.open(WITNESSES/'catalog.json.gz', 'rt', encoding='utf-8') as stream:
            catalog = json.load(stream)
        source = {tuple(c['parameters']): c for c in catalog['cases']}
        if set(source) != set(map(parameters, rows)):
            raise ValueError('The CSV and archived source catalog contain different SRG parameters')
        for row in rows:
            c = source[parameters(row)]
            recorded = (row['class_id'], row['catalog_status'], row['is_complement'],
                        row['source_page'], int(row['source_row']))
            original = (c['class_id'], c['status'], str(c['is_complement']).lower(),
                        c['source_url'], c['source_row'])
            if recorded != original:
                raise ValueError(f'Source catalog disagrees at {parameters(row)}')
    if args.case:
        rows = [r for r in rows if parameters(r) == tuple(args.case)]
        if not rows:
            parser.error('parameter tuple does not occur in the snapshot')

    table = table_index(rows, LEVELS if args.level is None else [args.level])
    if args.index:
        actual = Counter((p.name, m) for p in WITNESSES.glob('*.zip') for m in archive(p.name).namelist())
        if set(actual) != set(table) or any(count != 1 for count in actual.values()):
            raise ValueError('Unexpected, missing or duplicate archived witnesses')
    if args.workers > 1:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for _ in pool.map(replay_job, table.items(), chunksize=5):
                pass
    else:
        for key, expected in table.items():
            member = replay(key, expected, not args.index)
            if args.case:
                print(f"PASS {member}  alpha={expected[-2]}  bound={expected[-1]}")
    action = 'Matched metadata for' if args.index else 'Exactly verified'
    print(f'{action} {len(table)} witnesses covering {len(rows)} parameter rows.')


if __name__ == '__main__':
    main()
