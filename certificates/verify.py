#!/usr/bin/env python3
"""Check the exact nonexistence certificates for Theorem 1 and the two five-point bounds."""

import argparse
from fractions import Fraction
import json
from math import isqrt
from pathlib import Path
import sys

from ly_nf import read_json, verify


HERE = Path(__file__).resolve().parent
# Graph parameters and the six- and five-point bounds asserted in Theorem 1.
CASES = {
    351:  ((351, 140, 73, 44), {6: 348}),
    550:  ((550, 162, 75, 36), {6: 506, 5: 546}),
    703:  ((703, 182, 81, 35), {6: 592, 5: 662}),
    1344: ((1344, 221, 88, 26), {6: 1307}),
}


def embedding(parameters):
    """Derive (n, a, b) from the hypothetical SRG as in Section 4.1."""
    v, degree, lam, mu = parameters
    if mu <= 0 or v - 2 * degree + lam <= 0:
        raise ValueError("The graph and its complement must be connected")
    delta = (lam - mu) ** 2 + 4 * (degree - mu)
    root = isqrt(delta)
    if root * root != delta:
        raise ValueError("Expected rational eigenvalues for these four graphs")
    r = Fraction(lam - mu + root, 2)
    s = Fraction(lam - mu - root, 2)
    n = (-degree - s * (v - 1)) / (r - s)
    if n.denominator != 1 or n <= 0:
        raise ValueError("Invalid eigenspace dimension")
    return int(n), -(r + 1) / (v - degree - 1), r / degree


def check_case(v, level, directory, include_rows):
    parameters, bounds = CASES[v]
    n, a, b = embedding(parameters)
    # The worked five-point example is the compact rational witness of Appendix A.
    suffix = '.json' if (v, level) == (550, 5) else '.json.gz'
    path = directory / f'{v}_h{level}{suffix}'
    raw = read_json(path)
    actual = (raw['n'], Fraction(raw['a']), Fraction(raw['b']), raw['h'], raw['d'])
    if actual != (n, a, b, level, 5):
        raise ValueError(f'{path.name}: model parameters disagree with the SRG embedding')
    if 'v' in raw and raw['v'] != v:
        raise ValueError(f'{path.name}: inconsistent graph order')
    result = verify(raw, target=bounds[level], include_rows=include_rows)
    if result['bound'] != bounds[level] or result['bound'] >= v:
        raise ValueError(f'{path.name}: expected integer bound {bounds[level]} < {v}')
    return dict(srg=list(parameters), n=n, a=str(a), b=str(b), h=level, d=5,
                witness=path.name, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--all', action='store_true', help='check all six witnesses')
    group.add_argument('--order', type=int, choices=CASES, help='graph order v')
    parser.add_argument('--level', type=int, choices=(5, 6),
                        help='point level (one order defaults to 6)')
    parser.add_argument('--report', type=Path, help='write exact diagnostics as JSON')
    parser.add_argument('--rows', action='store_true',
                        help='include every block rank and row slack in --report')
    parser.add_argument('--data', type=Path, default=HERE / 'data',
                        help='directory containing the rational witness files')
    args = parser.parse_args()
    if args.rows and not args.report:
        parser.error('--rows requires --report')
    if args.all and args.level is not None:
        parser.error('--level is used with --order')
    if args.all:
        jobs = [(v, level) for v, (_, levels) in CASES.items() for level in levels]
    else:
        level = args.level or 6
        if level not in CASES[args.order][1]:
            parser.error(f'no level-{level} exclusion for v={args.order}')
        jobs = [(args.order, level)]
    results = []
    for v, level in jobs:
        try:
            result = check_case(v, level, args.data, args.rows)
        except (ArithmeticError, IndexError, KeyError, OSError, TypeError, ValueError) as exc:
            parser.exit(1, f'FAIL v={v} h={level}: {exc}\n')
        results.append(result)
        print(f"PASS v={v} h={level}: {result['dual_psd_blocks']} PSD blocks, "
              f"{result['coefficient_rows']} coefficient inequalities, "
              f"alpha={result['alpha']}, floor(alpha)={result['bound']} < {v}",
              flush=True)
    if args.report:
        args.report.write_text(json.dumps(results, indent=2) + '\n', encoding='utf-8')
    return 0


if __name__ == '__main__':
    sys.exit(main())
