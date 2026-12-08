#!/usr/bin/env python3
"""Independently check the four six-point witnesses using only Python 3.9+.

Each coefficient is a sum over ordered reference embeddings and ordered
test-point pairs. Bordered Gram determinants give the projected inner products.
The explicit Gegenbauer polynomial replaces the recurrence used by verify.py.
The four supplied six-point witnesses have positive definite blocks. This
checker applies Sylvester's criterion; verify.py also accepts singular blocks.
"""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, permutations, product
from math import factorial, isqrt, lcm, prod
from pathlib import Path


CASES = {
    351: ((351, 140, 73, 44), 348),
    550: ((550, 162, 75, 36), 506),
    703: ((703, 182, 81, 35), 592),
    1344: ((1344, 221, 88, 26), 1307),
}
LEVEL = 6
CUTOFF = 5


def embedding(parameters):
    v, k, lam, mu = parameters
    discriminant = (lam - mu) ** 2 + 4 * (k - mu)
    root = isqrt(discriminant)
    if root**2 != discriminant or min(mu, v - 2*k + lam) <= 0:
        raise ValueError(f"Invalid primitive SRG parameters {parameters}")
    r = Fraction(lam - mu + root, 2)
    s = Fraction(lam - mu - root, 2)
    n = (-k - s * (v - 1)) / (r - s)
    if n.denominator != 1 or n < LEVEL or s != -3:
        raise ValueError(f"Invalid eigenspace for {parameters}")
    return int(n), -(r + 1) / (v - k - 1), r / k


def edges(order):
    return tuple(combinations(range(order), 2))


def encode(flags):
    mask = 0
    for flag in flags:
        mask = 2 * mask + flag
    return mask


def adjacency(order, mask):
    matrix = [[0] * order for _ in range(order)]
    for bit, (i, j) in enumerate(reversed(edges(order))):
        matrix[i][j] = matrix[j][i] = (mask >> bit) & 1
    return matrix


def induced_mask(matrix, vertices):
    return encode(matrix[i][j] for i, j in combinations(vertices, 2))


@lru_cache(maxsize=None)
def graph_types(order):
    """Generate unlabeled graphs by adding one vertex in all possible ways."""
    if order < 2:
        return (0,)
    relabelings = [
        tuple((p[i], p[j]) for i, j in edges(order))
        for p in permutations(range(order))
    ]
    representatives = set()
    for smaller in graph_types(order-1):
        old = adjacency(order-1, smaller)
        for neighborhood in product(range(2), repeat=order-1):
            matrix = [row + [flag] for row, flag in zip(old, neighborhood)]
            matrix.append([*neighborhood, 0])
            mask = min(encode(matrix[i][j] for i, j in pairs) for pairs in relabelings)
            representatives.add(mask)
    return tuple(sorted(representatives))


@lru_cache(maxsize=65536)
def determinant(matrix):
    """Laplace expansion for the small Gram and bordered Gram matrices."""
    if not matrix:
        return 1
    return sum((-1)**j * entry *
               determinant(tuple(row[:j] + row[j+1:] for row in matrix[1:]))
               for j, entry in enumerate(matrix[0]) if entry)


@lru_cache(maxsize=32768)
def projected(t, u, v, gram):
    bordered = tuple((*row, entry) for row, entry in zip(gram, v)) + ((*u, t),)
    return determinant(bordered) / determinant(gram)


@lru_cache(maxsize=32768)
def gegenbauer(q, degree, inner, squared_norm_product):
    """Homogenized C_degree^lambda, divided by C_degree^lambda(1)."""
    lam = Fraction(q - 2, 2)
    def rising(x, k):
        return prod(x + i for i in range(k))
    total = Fraction(0)
    for j in range(degree // 2 + 1):
        power = degree - 2*j
        total += ((-1)**j * rising(lam, degree-j) * (2 * inner)**power *
                  squared_norm_product**j / (factorial(j) * factorial(power)))
    return total * factorial(degree) / rising(2 * lam, degree)


def positive_definite(matrix):
    """Use integer Bareiss elimination to determine the leading-minor signs."""
    if any(matrix[i][j] != matrix[j][i]
           for i, row in enumerate(matrix) for j in range(i)):
        return False
    data = []
    for row in matrix:
        scale = lcm(*(value.denominator for value in row))
        data.append([int(scale * value) for value in row])
    previous = 1
    for k in range(len(data)):
        pivot = data[k][k]
        if pivot <= 0:
            return False
        for i in range(k+1, len(data)):
            for j in range(k+1, len(data)):
                numerator = pivot * data[i][j] - data[i][k] * data[k][j]
                data[i][j], remainder = divmod(numerator, previous)
                if remainder:
                    raise ArithmeticError("Bareiss division was not exact")
        previous = pivot
    return True


def load_blocks(raw, a, b):
    blocks = {}
    pos = 0
    for m in range(LEVEL - 1):
        for mask in graph_types(m):
            adj = adjacency(m, mask)
            gram = [[Fraction(1) if i == j else (a,b)[adj[i][j]]
                     for j in range(m)] for i in range(m)]
            if m and not positive_definite(gram):
                raise ValueError(f"Non-positive-definite reference {(m, mask)}")
            for k in range(CUTOFF + 1):
                size = 1 if m == 0 else 2**m + int(k == 0)
                key = m, mask, k
                if pos >= len(raw):
                    raise ValueError(f"Missing matrix for {key}")
                matrix = raw[pos]
                if len(matrix) != size or any(len(row) != size for row in matrix):
                    raise ValueError(f"Incorrect matrix dimensions at {key}")
                parsed = [[Fraction(value) for value in row] for row in matrix]
                if not positive_definite(parsed):
                    raise ValueError(f"Block {key} failed the positive-definite test")
                blocks[key] = parsed
                pos += 1
    if pos != len(raw):
        raise ValueError("Unexpected additional matrices")
    return blocks


def row_pairing(n, a, b, order, mask, blocks):
    adj = adjacency(order, mask)
    vertices = tuple(range(order))
    automorphisms = sum(induced_mask(adj, p) == mask for p in permutations(vertices))

    def gram(i, j):
        return Fraction(1) if i == j else (a, b)[adj[i][j]]

    coefficients = Counter()
    for m in range(max(0, order-2), min(order, LEVEL-2) + 1):
        for ref in permutations(vertices, m):
            ref_mask = induced_mask(adj, ref)
            if (m, ref_mask, 0) not in blocks:
                continue
            ref_gram = tuple(tuple(gram(i, j) for j in ref) for i in ref)
            # At degree zero realize the star weight in the first reference
            # coordinate, assigning zero to the other reference coordinates.
            active = [i for i in vertices if i not in ref[1:]]
            for i, j in product(active, repeat=2):
                if len(set(ref) | {i, j}) != order:
                    continue
                u = tuple(gram(h, i) for h in ref)
                v = tuple(gram(h, j) for h in ref)
                inner = projected(gram(i, j), u, v, ref_gram)
                norm_product = (projected(Fraction(1), u, u, ref_gram) *
                                projected(Fraction(1), v, v, ref_gram))
                def coordinate(x, k):
                    if not ref or x in ref:
                        return 0
                    return int(k == 0) + encode(adj[h][x] for h in ref)
                for k in range(CUTOFF + 1):
                    if k and (i in ref or j in ref):
                        continue
                    block = (m, ref_mask, k)
                    x, y = sorted((coordinate(i, k), coordinate(j, k)))
                    coefficients[block, x, y] += gegenbauer(n-m, k, inner, norm_product)
    return sum(value * blocks[block][i][j]
               for (block, i, j), value in coefficients.items()) / automorphisms


def verify(order):
    parameters, expected = CASES[order]
    n, a, b = embedding(parameters)
    path = Path(__file__).resolve().parent / "data" / f"{order}_h6.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        cert = json.load(handle)
    supplied = cert["n"], Fraction(cert["a"]), Fraction(cert["b"]), cert["h"], cert["d"]
    if supplied != (n, a, b, LEVEL, CUTOFF):
        raise ValueError(f"Spherical input mismatch for v={order}")
    alpha = Fraction(cert["alpha"])
    bound = alpha.numerator // alpha.denominator
    if bound != expected or bound >= order:
        raise ValueError(f"Incorrect upper bound for v={order}")
    blocks = load_blocks(cert["blocks"], a, b)
    count = 0
    for size in range(1, LEVEL + 1):
        rhs = alpha-1 if size == 1 else -int(size == 2)
        for mask in graph_types(size):
            if row_pairing(n, a, b, size, mask, blocks) > rhs:
                raise ValueError(f"Coefficient inequality failed: v={order}, P=({size},{mask})")
            count += 1
    print(f"v={order}: {bound} < {order}, {len(blocks)} positive definite blocks, "
          f"{count} coefficient inequalities", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--order", type=int, choices=sorted(CASES), help="check a single graph order")
    args = parser.parse_args()
    for order in ([args.order] if args.order else CASES):
        verify(order)


if __name__ == "__main__":
    main()
