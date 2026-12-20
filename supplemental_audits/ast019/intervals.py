"""Outward intervals for the isolated AST-019 E01 pytest audit."""
from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache

SCALE = 10**24


@dataclass(frozen=True)
class Box:
    """Closed interval with integer endpoints on a fixed decimal grid."""

    lo: int
    hi: int

    def __post_init__(self):
        if self.lo > self.hi:
            raise ValueError("Reversed bounds")

    @classmethod
    def ratio(cls, a: int, b: int = 1):
        if b <= 0:
            raise ValueError("Positive denominator required")
        return cls(a*SCALE//b, -(-a*SCALE//b))

    @classmethod
    def fraction(cls, x: Fraction):
        return cls.ratio(x.numerator, x.denominator)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __add__(self, other):
        return Box(self.lo + other.lo, self.hi + other.hi)

    def __mul__(self, other):
        products = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Box(min(products)//SCALE, -(-max(products)//SCALE))

    def __truediv__(self, other):
        if other.lo <= 0:
            raise ValueError("Unresolved denominator")
        low = other.hi if self.lo >= 0 else other.lo
        high = other.lo if self.hi >= 0 else other.hi
        return Box(self.lo*SCALE//low, -(-self.hi*SCALE//high))

    def __abs__(self):
        if self.hi < 0:
            return -self
        return Box(max(0, self.lo), max(-self.lo, self.hi))

    def exp(self):
        return Box(_elementary(self.lo, "exp").lo, _elementary(self.hi, "exp").hi)

    def log(self):
        if self.lo <= 0:
            raise ValueError("Log requires a strictly positive interval")
        return Box(_elementary(self.lo, "ln").lo, _elementary(self.hi, "ln").hi)

    def power(self, n: int):
        if n < 0:
            raise ValueError("Nonnegative exponent required")
        value = ONE
        for _ in range(n):
            value = value * self
        return value

    def contains(self, value: Fraction):
        return self.lo <= value * SCALE <= self.hi

    def overlaps(self, other):
        return max(self.lo, other.lo) <= min(self.hi, other.hi)

    @property
    def mid(self):
        return (self.lo + self.hi) / (2*SCALE)

    def text(self, digits=16):
        """Export both endpoints, rounding outwards again."""
        if not 0 <= digits <= 24:
            raise ValueError("Unsupported precision")
        unit = 10**(24-digits)
        return tuple(format(Decimal(v).scaleb(-digits), "f")
                     for v in (self.lo//unit, -(-self.hi//unit)))


ZERO, ONE, HALF = Box.ratio(0), Box.ratio(1), Box.ratio(1, 2)


@lru_cache(maxsize=16384)
def _elementary(tick: int, name: str) -> Box:
    # Decimal exp and ln round to nearest. Enclose by adjacent representable
    # numbers before converting the two endpoints back to integer ticks.
    with localcontext() as ctx:
        ctx.prec = 64
        arg = Decimal(tick).scaleb(-24)
        assert Fraction(arg) == Fraction(tick, SCALE)
        value = arg.exp() if name == "exp" else arg.ln()
        if value == 0:
            return ZERO
        return Box(Box.fraction(Fraction(value.next_minus())).lo,
                   Box.fraction(Fraction(value.next_plus())).hi)


def log_height() -> Box:
    """Bound log(10**11) by rational atanh series and geometric remainders."""
    def log_ratio(d):
        r = Fraction(1, d)
        lower = 2 * sum(r**k / k for k in range(1, 80, 2))
        return lower, lower + 2*r**81 / (81*(1-r*r))

    two = log_ratio(3)
    five_fourths = log_ratio(9)
    bounds = [Box.fraction(11*(3*a+b)) for a, b in zip(two, five_fourths)]
    return Box(bounds[0].lo, bounds[1].hi)
