"""Exact SRG embeddings and arithmetic in real quadratic number fields."""

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache, total_ordering
from math import isqrt, lcm, sqrt
import re

_NUMBER = r'[+-]?\d+(?:/\d+)?'
_QUADRATIC = re.compile(rf'({_NUMBER})([+-]\d+(?:/\d+)?)\*sqrt\((\d+)\)')


@lru_cache(maxsize=None)
def squarefree_part(radicand):
    """Return (s, d) with radicand = s² d and d squarefree."""
    if not isinstance(radicand, int) or radicand <= 0:
        raise ValueError('A quadratic radicand must be a positive integer')
    remaining = radicand
    square, squarefree, prime = 1, 1, 2
    while prime * prime <= remaining:
        exponent = 0
        while remaining % prime == 0:
            remaining //= prime
            exponent += 1
        square *= prime ** (exponent // 2)
        if exponent % 2:
            squarefree *= prime
        prime = 3 if prime == 2 else prime + 2
    return square, squarefree * remaining


def quadratic(p, q, d):
    """Return the exact number p + q√d, reduced to Fraction when rational."""
    p, q = Fraction(p), Fraction(q)
    if not q:
        return p
    s, d = squarefree_part(d)
    q *= s
    return p + q if d == 1 else Quadratic(p, q, d)


@total_ordering
@dataclass(frozen=True, eq=False)
class Quadratic:
    """An irrational number p + q√d with d squarefree and q nonzero.

    Use quadratic() to normalize external values. Arithmetic returns a
    Fraction whenever the radical part cancels exactly.
    """

    __slots__ = ('p', 'q', 'd')

    p: Fraction
    q: Fraction
    d: int

    def _other(self, other):
        if isinstance(other, Quadratic):
            if self.d != other.d:
                return NotImplemented
            return other.p, other.q
        if isinstance(other, (int, Fraction)):
            return Fraction(other), Fraction(0)
        return NotImplemented

    def _new(self, p, q):
        return Quadratic(p, q, self.d) if q else p

    def _sign(self, p, q):
        if not q:
            return (p > 0) - (p < 0)
        if not p or (p > 0) == (q > 0):
            return 1 if q > 0 else -1
        square_difference = p * p - self.d * q * q
        return ((square_difference > 0) - (square_difference < 0)) * (1 if p > 0 else -1)

    def __str__(self):
        sign = '+' if self.q > 0 else '-'
        return f'{self.p}{sign}{abs(self.q)}*sqrt({self.d})'

    def __float__(self):
        value = float(self.p) + float(self.q) * sqrt(self.d)
        if self.p and (self.p > 0) != (self.q > 0):
            # Avoid cancellation in p+q√d when the components nearly cancel.
            return float(self.p * self.p - self.d * self.q * self.q) / (
                float(self.p) - float(self.q) * sqrt(self.d))
        return value

    def __floor__(self):
        denominator = lcm(self.p.denominator, self.q.denominator)
        constant = self.p.numerator * (denominator // self.p.denominator)
        radical = self.q.numerator * (denominator // self.q.denominator)
        root_floor = isqrt(self.d * radical * radical)
        term_floor = root_floor if radical > 0 else -root_floor - 1
        return (constant + term_floor) // denominator

    def __eq__(self, other):
        return (isinstance(other, Quadratic)
                and (self.p, self.q, self.d) == (other.p, other.q, other.d))

    def __hash__(self):
        return hash((self.p, self.q, self.d))

    def __lt__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        return self._sign(self.p - p, self.q - q) < 0

    def __neg__(self):
        return self._new(-self.p, -self.q)

    def __abs__(self):
        return -self if self < 0 else self

    def __add__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        return self._new(self.p + p, self.q + q)

    __radd__ = __add__

    def __sub__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        return self._new(self.p - p, self.q - q)

    def __rsub__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        return self._new(p - self.p, q - self.q)

    def __mul__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        if not q:
            return self._new(self.p * p, self.q * p)
        return self._new(self.p * p + self.d * self.q * q, self.p * q + self.q * p)

    __rmul__ = __mul__

    def __truediv__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        if not q:
            return self._new(self.p / p, self.q / p)
        norm = p * p - self.d * q * q
        return self._new((self.p * p - self.d * self.q * q) / norm,
                         (self.q * p - self.p * q) / norm)

    def __rtruediv__(self, other):
        parts = self._other(other)
        if parts is NotImplemented:
            return NotImplemented
        p, q = parts
        norm = self.p * self.p - self.d * self.q * self.q
        return self._new((self.p * p - self.d * self.q * q) / norm,
                         (self.p * q - self.q * p) / norm)

    def __pow__(self, exponent):
        if not isinstance(exponent, int):
            return NotImplemented
        if exponent < 0:
            return Fraction(1) / self ** -exponent
        product, power = Fraction(1), self
        while exponent:
            if exponent % 2:
                product *= power
            exponent //= 2
            if exponent:
                power *= power
        return product


def decode_number(value):
    """Decode a rational or the exact text emitted by encode_number."""
    if isinstance(value, (Fraction, Quadratic)):
        return value
    if isinstance(value, str):
        match = _QUADRATIC.fullmatch(value)
        if match:
            p, q, d = match.groups()
            return quadratic(p, q, int(d))
    if type(value) not in (str, int):
        raise TypeError('Exact numbers must be integers or exact rational/quadratic values')
    return Fraction(value)


def encode_number(value):
    return str(decode_number(value))


def embeddings(parameters):
    """Derive every injective restricted-eigenspace embedding as exact text.

    The result is sorted by dimension, then by r before s. Invalid SRG
    identities and absent two-distance projections raise ValueError.
    """
    if len(parameters) != 4 or any(type(value) is not int for value in parameters):
        raise ValueError('SRG parameters must be four integers (v,k,lambda,mu)')
    v, k, lam, mu = parameters
    nonadjacent_valency = v - k - 1
    if not (v >= 3 and 0 < k < v - 1 and 0 <= lam < k and 0 <= mu <= k):
        raise ValueError('SRG parameters are outside the two-distance domain')
    if k * (k - lam - 1) != nonadjacent_valency * mu:
        raise ValueError('SRG edge-count identity fails')
    if (v * k) % 2 or (v * k * lam) % 6:
        raise ValueError('SRG edge or triangle count is nonintegral')
    difference = lam - mu
    discriminant = difference**2 + 4 * (k - mu)
    if discriminant <= 0:
        raise ValueError('Distinct restricted eigenvalues are required')
    root = isqrt(discriminant)
    if root**2 == discriminant:
        r, s = Fraction(difference + root, 2), Fraction(difference - root, 2)
        if r.denominator != 1 or s.denominator != 1:
            raise ValueError('Rational restricted eigenvalues must be integers')
        f = (-k - (v - 1) * s) / (r - s)
        g = (k + (v - 1) * r) / (r - s)
    else:
        if 2 * k + (v - 1) * difference != 0 or (v - 1) % 2:
            raise ValueError('Quadratic conjugate eigenvalues lack equal integral multiplicities')
        r = quadratic(Fraction(difference, 2), Fraction(1, 2), discriminant)
        s = quadratic(Fraction(difference, 2), Fraction(-1, 2), discriminant)
        f = g = Fraction(v - 1, 2)
    if any(m.denominator != 1 or m <= 0 for m in (f, g)):
        raise ValueError('Restricted eigenvalues must have positive integral multiplicities')
    if (1 + f + g != v or k + f * r + g * s != 0
            or k*k + f*r*r + g*s*s != v*k):
        raise ValueError('The SRG spectral trace identities fail')

    result = []
    for label, eigenvalue, dimension in (('r', r, int(f)), ('s', s, int(g))):
        adjacent = eigenvalue / k
        nonadjacent = -(eigenvalue + 1) / nonadjacent_valency
        a, b = sorted((adjacent, nonadjacent))
        if dimension >= 2 and -1 <= a < b < 1:
            result.append({'eigenspace': label, 'n': dimension, 'multiplicity': dimension,
                           'r': str(r), 's': str(s), 'r_multiplicity': int(f), 's_multiplicity': int(g),
                           'a': str(a), 'b': str(b),
                           'eigenvalue': str(eigenvalue), 'adjacent': str(adjacent),
                           'nonadjacent': str(nonadjacent)})
    if not result:
        raise ValueError('Neither restricted eigenspace gives an injective two-distance embedding')
    return sorted(result, key=lambda entry: (entry['n'], entry['eigenspace']))
