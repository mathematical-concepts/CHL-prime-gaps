"""Exact finite-sieve diagnostics for AST-019. No production model or CLI."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import prod
from typing import Iterable

from chl_kernel.primes import primes_upto, reduced_residues


class Wheel:
    """Oracle A. Read consecutive gaps cyclically, including the last two pairs."""

    def __init__(self, cutoff: int):
        if not 2 <= cutoff <= 13:
            raise ValueError("Full wheels are limited to cutoffs 2 through 13")
        self.period = prod(primes_upto(cutoff))
        units = reduced_residues(self.period)
        self.units = frozenset(units)
        following = units[1:] + (units[0] + self.period,)
        self.gaps = tuple(b - a for a, b in zip(units, following))
        self.count = Counter(self.gaps)
        self.joint = Counter(zip(self.gaps, self.gaps[1:] + self.gaps[:1]))

    def endpoint_count(self, *offsets: int) -> int:
        """Count shifts with a unit at zero and at every listed offset."""
        return sum(
            all((start + h) % self.period in self.units for h in offsets)
            for start in self.units
        )

    def kernel(self, g: int, h: int) -> Fraction | None:
        if not self.count[g]:
            return None
        return Fraction(self.joint[g, h], self.count[g])


@dataclass(frozen=True)
class Void:
    """Integer sums over residue vectors. Entry k counts k-subsets of survivors."""

    moments: tuple[int, ...]

    @property
    def endpoints(self) -> int:
        return self.moments[0]

    @property
    def empty(self) -> int:
        return sum(self.moments[::2]) - sum(self.moments[1::2])

    @property
    def probability(self) -> Fraction | None:
        return Fraction(self.empty, self.endpoints) if self.endpoints else None

    @property
    def mean(self) -> Fraction | None:
        if not self.endpoints:
            return None
        return Fraction(self.moments[1] if len(self.moments) > 1 else 0, self.endpoints)

    def bounds(self, order: int) -> tuple[Fraction, Fraction] | None:
        """Intersect the clipped Bonferroni intervals through the given order."""
        if order < 0:
            raise ValueError("Negative truncation order")
        if not self.endpoints:
            return None
        lo, hi, partial = 0, self.endpoints, 0
        for k, term in enumerate(self.moments[:order + 1]):
            if k % 2:
                partial -= term
                lo = max(lo, partial)
            else:
                partial += term
                hi = min(hi, partial)
        if order >= len(self.moments) - 1:
            lo = hi = partial
        return Fraction(lo, self.endpoints), Fraction(hi, self.endpoints)


class LocalSieve:
    """Oracle B. Products of local counts followed by finite inclusion-exclusion."""

    def __init__(self, cutoff: int):
        if not 2 <= cutoff <= 47:
            raise ValueError("AST-019 cutoffs must be in [2, 47]")
        self.primes = primes_upto(cutoff)
        self.period = prod(self.primes)
        self.theta = Fraction(prod(p - 1 for p in self.primes), self.period)

    def count(self, offsets: Iterable[int]) -> int:
        """Numerator of V with common denominator the primorial."""
        points = tuple(offsets)
        total = 1
        for p in self.primes:
            total *= p - len({x % p for x in points})
            if not total:
                break
        return total

    def void(self, endpoints: Iterable[int], interior: Iterable[int]) -> Void:
        fixed = tuple(sorted(set(endpoints)))
        base = self.count(fixed)
        if not base:
            return Void((0,))
        # A point forbidden by the endpoints has zero contribution in every
        # superset. This also prunes odd offsets when zero must survive.
        possible = [i for i in sorted(set(interior)) if self.count((*fixed, i))]
        if len(possible) > 20:
            raise ValueError("Exact subset budget exceeded")
        terms = [base]
        for k in range(1, len(possible) + 1):
            subtotal = sum(self.count(fixed + subset) for subset in combinations(possible, k))
            terms.append(subtotal)
            if subtotal == 0:  # every term is nonnegative, so all higher terms vanish
                break
        return Void(tuple(terms))

    def pair(self, g: int, h: int) -> Pair:
        if min(g, h) <= 0:
            raise ValueError("Gaps must be positive")
        if g + h > 48:
            raise ValueError("Outside the small-gap audit window")
        triple = (0, g, g + h)
        past = range(1, g)
        future = range(g + 1, g + h)
        return Pair(
            self.void((0, g), past),
            self.void(triple, (*past, *future)),
            self.void(triple, future),
            self.void(triple, past),
        )


@dataclass(frozen=True)
class Pair:
    previous: Void
    both: Void
    future: Void
    history: Void

    @property
    def kernel(self) -> Fraction | None:
        if not self.previous.empty:
            return None
        return Fraction(self.both.empty, self.previous.empty)

    @property
    def correction(self) -> Fraction | None:
        q2, q3 = self.previous.probability, self.both.probability
        if not q2 or q3 is None:
            return None
        return q3 / q2
