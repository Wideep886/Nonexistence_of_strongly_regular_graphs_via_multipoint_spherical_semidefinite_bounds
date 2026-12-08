"""Exact LY_NF model and verifier, using only the Python standard library."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
import argparse
import gzip
import json
from math import floor

if __package__:
    from .embedding import decode_number
else:
    from embedding import decode_number


def triangle(num_vertices):
    return tuple(combinations(range(num_vertices), 2))


@lru_cache(maxsize=None)
def graph_types(order):
    """One graph per orbit, with the size of its automorphism group."""
    edges = triangle(order)
    bit = {edge: 1 << (len(edges) - index - 1)
           for index, edge in enumerate(edges)}
    permutations_of_bits = [
        tuple(bit[tuple(sorted((perm[i], perm[j])))] for i, j in edges)
        for perm in permutations(range(order))
    ]
    seen = set()
    result = []
    for mask in range(1 << len(edges)):
        if mask in seen:
            continue
        active = [index for index, edge in enumerate(edges) if mask & bit[edge]]
        orbit = {sum(perm[index] for index in active) for perm in permutations_of_bits}
        seen.update(orbit)
        adjacency = tuple(tuple(int(i != j and bool(mask & bit[tuple(sorted((i, j)))]))
                                for j in range(order)) for i in range(order))
        result.append((mask, adjacency, len(permutations_of_bits) // len(orbit)))
    return tuple(result)


def gram(adjacency, a, b):
    return [[Q(1) if i == j else (a, b)[flag] for j, flag in enumerate(row)]
            for i, row in enumerate(adjacency)]


def psd_rank(matrix):
    """Exact Schur complements with the required zero-pivot row test."""
    data = [[decode_number(value) for value in row] for row in matrix]
    rank = 0
    for k, row in enumerate(data):
        pivot = row[k]
        if pivot < 0:
            return None
        if pivot == 0:
            if any(row[k+1:]):
                return None
            continue
        rank += 1
        for i in range(k+1, len(data)):
            if row[i]:
                factor = row[i] / pivot
                for j in range(i, len(data)):
                    updated = data[i][j] - factor * row[j]
                    data[i][j] = data[j][i] = updated
    return rank


def inverse(matrix):
    n = len(matrix)
    augmented = [row[:] + [Q(i == j) for j in range(n)]
                 for i, row in enumerate(matrix)]
    for k in range(n):
        pivot = augmented[k][k]
        augmented[k] = [entry / pivot for entry in augmented[k]]
        for i in range(n):
            if i != k:
                factor = augmented[i][k]
                augmented[i] = [u - factor * v for u, v in zip(augmented[i], augmented[k])]
    return [row[n:] for row in augmented]


def kernel(q, d, residual, product):
    """Recurrence (5) in residual inner-product and squared-norm coordinates."""
    values = [Q(1)]
    if d:
        values.append(residual)
    for k in range(1, d):
        values.append(((2*k + q - 2) * residual * values[k]
                       - k * product * values[k-1]) / (k + q - 2))
    return values


def binary_index(flags):
    label = 0
    for flag in flags:
        label = 2 * label + flag
    return label


@lru_cache(maxsize=None)
def supported_terms(adjacency, m):
    """Count the embeddings in (19), retaining their exterior labels."""
    order = len(adjacency)
    ref_edges = triangle(m)
    terms = Counter()
    for reference in permutations(range(order), m):
        mask = binary_index(adjacency[reference[i]][reference[j]] for i, j in ref_edges)
        exterior = tuple(i for i in range(order) if i not in reference)
        labels = tuple(binary_index(adjacency[j][i] for j in reference) for i in exterior)
        pair_flag = adjacency[exterior[0]][exterior[1]] if len(exterior) == 2 else None
        terms[mask, tuple(sorted(labels)), pair_flag] += 1
    return terms


def model(n, a, b, h, d):
    """Build exact upper-triangular trace coefficients directly inside each F."""
    a, b = decode_number(a), decode_number(b)
    if not (2 <= h <= min(n, 6) and -1 <= a < b < 1 and d >= 0):
        raise ValueError("Unsupported LY_NF inputs")
    types = {}
    refs = {}
    blocks = []
    for k in range(d + 1):
        blocks.append((0, 0, k, 1))
    for order in range(1, h+1):
        types[order] = []
        for mask, adjacency, automorphisms in graph_types(order):
            matrix = gram(adjacency, a, b)
            rank = psd_rank(matrix)
            if rank is None:
                continue
            types[order].append((mask, adjacency, automorphisms))
            if order > h-2 or rank < order:
                continue
            first = len(blocks)
            for k in range(d+1):
                blocks.append((order, mask, k, (1 << order) + int(k == 0)))
            labels = [tuple((a, b)[(index >> shift) & 1]
                            for shift in reversed(range(order)))
                      for index in range(1 << order)]
            hinv = inverse(matrix)
            products = [[sum(x * weight for x, weight in zip(u, row)) for row in hinv]
                        for u in labels]
            cross = [[sum(x * y for x, y in zip(hu, v)) for v in labels] for hu in products]
            refs[order, mask] = (first, cross)

    @lru_cache(maxsize=None)
    def local(m, mask, u, v, t):
        _, cross = refs[m, mask]
        return kernel(n-m, d, t - cross[u][v], (1-cross[u][u]) * (1-cross[v][v]))

    rows = []
    for order, configurations in types.items():
        for mask, adjacency, automorphisms in configurations:
            terms = Counter()
            if order <= 2:
                t = Q(1) if order == 1 else (a, b)[mask]
                for k, coefficient in enumerate(kernel(n, d, t, Q(1))):
                    terms[k, 0, 0] = coefficient
            for m in range(max(1, order-2), min(order, h-2)+1):
                for (ref_mask, labels, pair_flag), multiplicity in supported_terms(adjacency, m).items():
                    ref = refs.get((m, ref_mask))
                    if ref is None:
                        continue
                    first, _ = ref
                    weight = Q(multiplicity, automorphisms)
                    if not labels:
                        terms[first, 0, 0] += weight
                    elif len(labels) == 1:
                        u = labels[0]
                        terms[first, 0, u+1] += 2 * weight
                        for k, coefficient in enumerate(local(m, ref_mask, u, u, Q(1))):
                            index = u + int(k == 0)
                            terms[first+k, index, index] += weight * coefficient
                    else:
                        u, v = labels
                        for k, coefficient in enumerate(local(m, ref_mask, u, v, (a, b)[pair_flag])):
                            shift = int(k == 0)
                            terms[first+k, u+shift, v+shift] += 2 * weight * coefficient
            rows.append((order, mask, {key: weight for key, weight in terms.items() if weight}))
    return blocks, rows


def bound_for_order(order, alpha):
    if order == 1:
        return alpha - 1
    return -1 if order == 2 else 0


def verify(certificate, target=None, *, include_rows=False):
    n, a, b, h, d = (certificate[key] for key in ('n', 'a', 'b', 'h', 'd'))
    blocks, rows = model(n, a, b, h, d)
    alpha = decode_number(certificate['alpha'])
    raw_blocks = certificate['blocks']
    if len(raw_blocks) != len(blocks):
        raise ValueError("Wrong number of dual blocks")
    if isinstance(raw_blocks[0], dict):
        keys = [(entry['m'], entry['mask'], entry['k']) for entry in raw_blocks]
        if keys != [spec[:3] for spec in blocks]:
            raise ValueError("Wrong labels or order in dual blocks")
        raw_blocks = [entry['Z'] for entry in raw_blocks]
    matrices = [[[decode_number(v) for v in row] for row in matrix] for matrix in raw_blocks]
    ranks = []
    for spec, matrix in zip(blocks, matrices):
        size = spec[-1]
        if len(matrix) != size or any(len(row) != size for row in matrix):
            raise ValueError(f"Wrong matrix size in {spec}")
        if any(matrix[i][j] != matrix[j][i] for i in range(size) for j in range(i)):
            raise ValueError(f"Asymmetric matrix in {spec}")
        rank = psd_rank(matrix)
        if rank is None:
            raise ValueError(f"Non-PSD matrix in {spec}")
        ranks.append(rank)
    slacks = [
        (bound_for_order(order, alpha) - sum(coefficient * matrices[block][i][j]
          for (block, i, j), coefficient in terms.items()), order, mask)
        for order, mask, terms in rows
    ]
    slack, order, mask = min(slacks)
    if slack < 0:
        raise ValueError(f"Negative coefficient slack at F=({order},{mask}): {slack}")
    if target is not None and alpha >= target + 1:
        raise ValueError(f"alpha misses Table 1 target {target}")
    result = {
        'bound': floor(alpha),
        'alpha': str(alpha),
        'minimum_coefficient_slack': str(slack),
        'dual_psd_blocks': len(blocks),
        'coefficient_rows': len(rows),
        'singular_dual_blocks': sum(r < spec[-1] for r, spec in zip(ranks, blocks)),
    }
    if include_rows:
        result['block_ranks'] = [
            dict(m=m, mask=mask, k=k, size=size, rank=rank)
            for (m, mask, k, size), rank in zip(blocks, ranks)
        ]
        result['row_slacks'] = [
            dict(order=order, mask=mask, slack=str(value))
            for value, order, mask in slacks
        ]
    if 'primal' in certificate:
        lower = verify_primal(certificate['primal'], blocks, rows)
        if lower > alpha:
            raise ValueError("Primal objective exceeds dual objective")
        result['primal_lower'] = str(lower)
        result['same_integer_floor'] = lower.numerator // lower.denominator == result['bound']
    return result


def verify_primal(raw_counts, blocks, rows):
    counts = [Q(value) for value in raw_counts]
    if len(counts) != len(rows) or counts[0] != 1 or min(counts) < 0:
        raise ValueError("Wrong primal counts, normalization or signs")
    sums = [[[Q(0) for _ in range(size)] for _ in range(size)] for _, _, _, size in blocks]
    for y, (_, _, terms) in zip(counts, rows):
        if y:
            for (block, i, j), coefficient in terms.items():
                entry = y * coefficient
                if i == j:
                    sums[block][i][j] += entry
                else:
                    entry /= 2
                    sums[block][i][j] += entry
                    sums[block][j][i] += entry
    for spec, matrix in zip(blocks, sums):
        if psd_rank(matrix) is None:
            raise ValueError(f"Non-PSD primal matrix in {spec}")
    return 1 + sum(y for y, (order, _, _) in zip(counts, rows) if order == 2)


def read_json(path):
    opener = gzip.open if path.suffix == '.gz' else open
    with opener(path, 'rt', encoding='utf-8') as stream:
        return json.load(stream)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('certificate', type=Path, nargs='*')
    parser.add_argument('--target', type=int)
    parser.add_argument('--table', type=Path, help='Path to the Table 1 case/target manifest')
    parser.add_argument('--directory', type=Path, help='Directory with files v_hLEVEL.json.gz')
    parser.add_argument('--require-primal', action='store_true', help='Require both objectives to have the table floor')
    parser.add_argument('--report', type=Path, help='Write all exact results as JSON')
    args = parser.parse_args()
    if bool(args.table) != bool(args.directory) or not (args.certificate or args.table):
        parser.error('Provide certificate paths or both --table and --directory')
    results = []
    if args.table:
        for case in read_json(args.table):
            v = case['srg'][0]
            for h, target in enumerate(case['bounds'], start=2):
                path = args.directory / f'{v}_h{h}.json.gz'
                entry = read_json(path)
                actual = tuple(entry[key] for key in ('n', 'a', 'b', 'h', 'd'))
                expected = case['n'], case['a'], case['b'], h, 5
                if actual != expected:
                    raise ValueError(f"Unexpected model inputs in {path}: {actual}")
                result = verify(entry, target)
                if args.require_primal and not (result.get('same_integer_floor') and result['bound'] == target):
                    raise ValueError(f"Missing the two-sided Table 1 floor in {path}")
                results.append(dict(v=v, h=h, table_bound=target, **result))
                print(f"v={v:4} h={h} table={target:4} verified={result['bound']:4} "
                      f"alpha={float(decode_number(result['alpha'])):.9f}", flush=True)
    for path in args.certificate:
        result = verify(read_json(path), args.target)
        results.append(dict(file=path.name, **result))
        print(f"{path.name} verified={result['bound']} alpha={float(decode_number(result['alpha'])):.9f}", flush=True)
    if args.report:
        args.report.write_text(json.dumps(results, indent=2) + '\n', encoding='utf-8')
    print(f"{len(results)} exact certificate(s) verified")


if __name__ == '__main__':
    main()
