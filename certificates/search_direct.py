#!/usr/bin/env python3
"""Search the exact LY_NF model with Clarabel and replay recovered rational witnesses."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
import gzip
import json
from math import exp, log, sqrt
from pathlib import Path
import sys
import time

import clarabel
import numpy as np
from scipy import sparse

from ly_nf import gram, graph_types, model, verify


def row_weights(n, a, b, rows, typical_order):
    """Scale by pair frequencies and a bounded Gram determinant correction."""
    adjacency_types = {order: {mask: adjacency for mask, adjacency, _ in graph_types(order)}
                       for order in set(order for order, _, _ in rows)}
    prob_b = np.clip(float(-a / (b - a)), 0.15, 0.85)
    weights = []
    for order, mask, _ in rows:
        b_edges = mask.bit_count()
        a_edges = order * (order - 1) // 2 - b_edges
        base = typical_order ** (order - 1) * prob_b ** b_edges * (1 - prob_b) ** a_edges
        determinant = np.linalg.det(np.array(gram(adjacency_types[order][mask], a, b), dtype=float))
        pair_determinants = (1 - float(a)**2)**a_edges * (1 - float(b)**2)**b_edges
        correction = 1.0
        if pair_determinants > 0 and n > order + 1:
            ratio = max(determinant / pair_determinants, 1e-6)
            correction = exp(np.clip((n - order - 1) / 2 * log(ratio), log(0.005), log(1e6)))
        weights.append(base * correction)
    return weights


def scaled_model(typical_order, blocks, rows, weights, alpha):
    diagonals = [np.zeros(size) for _, _, _, size in blocks]
    for weight, (_, _, terms) in zip(weights, rows):
        for (block, i, j), coeff in terms.items():
            if i == j:
                diagonals[block][i] += weight * abs(float(coeff))
    scales = [np.reciprocal(np.sqrt(np.maximum(mass, 1e-18))) for mass in diagonals]
    norms = [0.0] * len(blocks)
    for weight, (_, _, terms) in zip(weights, rows):
        for (block, i, j), coeff in terms.items():
            norms[block] = max(norms[block], weight * abs(float(coeff)) * scales[block][i] * scales[block][j])
    scales = [scale * sqrt(typical_order / (norm or 1)) for scale, norm in zip(scales, norms)]

    nrows = len(rows)
    offsets = [1]
    for _, _, _, size in blocks:
        offsets.append(offsets[-1] + size * (size + 1) // 2)
    dimensions = offsets[-1]
    cone_count = nrows + dimensions - 1
    indices_r, indices_c, values = [], [], []
    b = np.zeros(cone_count)
    cones = [clarabel.NonnegativeConeT(nrows)]
    for k, (weight, (order, _, terms)) in enumerate(zip(weights, rows)):
        indices_r.append(k)
        indices_c.append(0)
        values.append(1.0)
        b[k] = weight * ((float(alpha) if order == 1 else 0) - int(order <= 2)) / typical_order
        for (block, i, j), coeff in terms.items():
            indices_r.append(k)
            indices_c.append(offsets[block] + j * (j + 1) // 2 + i)
            entry = weight * float(coeff) * scales[block][i] * scales[block][j] / typical_order
            values.append(entry if i == j else entry / sqrt(2))
    for block, (_, _, _, size) in enumerate(blocks):
        cones.append(clarabel.PSDTriangleConeT(size))
        for j in range(size):
            for i in range(j + 1):
                variable = offsets[block] + j * (j + 1) // 2 + i
                row = nrows + variable - 1
                indices_r.append(row)
                indices_c.append(variable)
                values.append(-1.0)
                if i == j:
                    indices_r.append(row)
                    indices_c.append(0)
                    values.append(1.0)
    a = sparse.csc_matrix((values, (indices_r, indices_c)), shape=(cone_count, dimensions))
    objective = np.zeros(dimensions)
    objective[0] = -1.0
    return a, b, objective, cones, offsets, scales


def make_exact(n, a, b, h, d, alpha, blocks, offsets, scales, x):
    matrices = []
    for (_, _, _, size), offset, scale in zip(blocks, offsets, scales):
        z = [[None] * size for _ in range(size)]
        for j in range(size):
            for i in range(j + 1):
                entry = x[offset + j * (j + 1) // 2 + i] * scale[i] * scale[j]
                if i != j:
                    entry /= sqrt(2)
                z[i][j] = z[j][i] = str(Fraction(format(entry, '.17g')))
        matrices.append(z)
    return {'n': n, 'a': str(a), 'b': str(b), 'h': h, 'd': d,
            'alpha': str(alpha), 'blocks': matrices}


def search(case, h, target, directory, verbose=False, limit=100):
    started = time.perf_counter()
    v = case['srg'][0]
    n, a, b = (case[k] for k in ('n', 'a', 'b'))
    a, b = Fraction(a), Fraction(b)
    d = 5
    alpha = Fraction(target + 1) - Fraction(1, 2**20)
    blocks, rows = model(n, a, b, h, d)
    typical_order = n * (n + 3) / 2
    weights = row_weights(n, a, b, rows, typical_order)
    op, rhs, objective, cones, offsets, scales = scaled_model(
        typical_order, blocks, rows, weights, alpha)
    settings = clarabel.DefaultSettings()
    settings.max_threads = 1
    settings.max_iter = 350
    settings.tol_gap_abs = settings.tol_gap_rel = settings.tol_feas = 1e-9
    settings.verbose = verbose
    settings.time_limit = limit
    problem = clarabel.DefaultSolver(sparse.csc_matrix((len(objective), len(objective))),
                                     objective, op, rhs, cones, settings)
    solution = problem.solve()
    result = {'v': v, 'h': h, 'table_bound': target, 'status': str(solution.status),
              'solve_seconds': float(solution.solve_time), 'margin': solution.x[0]}
    try:
        certificate = make_exact(n, a, b, h, d, alpha, blocks, offsets, scales, solution.x)
        result.update(verify(certificate, target))
        certificate.update(v=v, table_bound=target)
        compressed = gzip.compress(json.dumps(certificate, separators=(',', ':')).encode(), mtime=0)
        with (directory / f'{v}_h{h}.json.gz').open('xb') as stream:
            stream.write(compressed)
    except (ArithmeticError, ValueError) as error:
        result['error'] = str(error)
    result.update(total_seconds=time.perf_counter() - started)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('manifest', type=Path, help='Table 1 input JSON')
    parser.add_argument('outdir', type=Path, help='directory for verified .json.gz certificates')
    parser.add_argument('--v', type=int, nargs='+')
    parser.add_argument('--levels', type=int, nargs='+')
    parser.add_argument('--workers', type=int, default=1)
    parser.add_argument('--verbose', action='store_true')
    parser.add_argument('--limit', type=int, default=100)
    args = parser.parse_args()
    by_v = {case['srg'][0]: case for case in json.loads(args.manifest.read_text())}
    chosen = args.v or list(by_v)
    levels = args.levels or range(2, 7)
    if len(chosen) != len(set(chosen)) or set(chosen) - set(by_v):
        parser.error('selected graph orders must be distinct and appear in the manifest')
    if len(levels) != len(set(levels)) or set(levels) - set(range(2, 7)):
        parser.error('select distinct levels between 2 and 6')
    if args.workers < 1 or args.limit < 1:
        parser.error('--workers and --limit must be positive')
    filenames = [args.outdir / f'{v}_h{h}.json.gz' for v in chosen for h in levels]
    for path in filenames:
        if path.exists():
            parser.error(f'{path} already exists; select a different output directory')
    args.outdir.mkdir(parents=True, exist_ok=True)
    runs = [(by_v[v], h, by_v[v]['bounds'][h-2], args.outdir, args.verbose, args.limit)
            for v in chosen for h in levels]
    results = []
    if args.workers == 1:
        for run in runs:
            result = search(*run)
            print(json.dumps(result), flush=True)
            results.append(result)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            futures = [pool.submit(search, *run) for run in runs]
            for future in as_completed(futures):
                result = future.result()
                print(json.dumps(result), flush=True)
                results.append(result)
    return int(any('error' in result for result in results))


if __name__ == '__main__':
    sys.exit(main())
