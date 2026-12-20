"""E01 and E01b at Y=47. Masks and oracle splits are fixed in advance."""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb, isclose, prod

from .intervals import Box, ONE, SCALE, ZERO, log_height
from .oracles import LocalSieve

TRIANGLE = tuple((g, h) for g in range(2, 31, 2) for h in range(2, 33-g, 2))
SQUARE = tuple((g, h) for g, h in TRIANGLE if max(g, h) <= 12)
ADDED = tuple(pair for pair in TRIANGLE if pair not in SQUARE)
EARLY = frozenset((g, h) for g, h in TRIANGLE if g+h == 32 and g > h)
EXPANDED = tuple((g, h) for g in range(2, 39, 2) for h in range(2, 41-g, 2))
RING = tuple((g, h) for g, h in EXPANDED if g+h > 32)
CAP_THREE = EARLY | frozenset((g, h) for g, h in RING if min(g, h) > 4)
RHO = ONE / log_height()


class MeteredSieve(LocalSieve):
    def __init__(self, budget, source):
        super().__init__(47)
        self.budget = budget
        self.source = source

    def count(self, offsets):
        self.budget.charge(self.source)
        return super().count(offsets)


@dataclass
class Series:
    terms: list[int]
    closed: bool

    def bounds(self, c: Box):
        """Unconditional on endpoint coin tosses, expressed in wheel counts."""
        lo, hi, partial = 0, self.terms[0]*SCALE, ZERO
        for k, n in enumerate(self.terms):
            term = Box.ratio(n) * c.power(k)
            partial = partial + (-term if k % 2 else term)
            if k % 2:
                lo = max(lo, partial.lo)
            else:
                hi = min(hi, partial.hi)
        if self.closed:
            lo, hi = max(lo, partial.lo), min(hi, partial.hi)
        return Box(lo, hi)


def bonferroni(sieve, endpoints, cap=None):
    """A. Never create subsets past the stopping order."""
    base = sieve.count(endpoints)
    if not base:
        return Series([0], True)
    terms = [base]
    sites = [i for i in range(2, endpoints[-1], 2) if i not in endpoints]
    if endpoints[-1] > 32:
        # A site already excluded by the endpoint residues contributes zero
        # in every superset. This filter has no access to the DP states.
        sites = [i for i in sites if sieve.count(endpoints + (i,))]
    for k in range(1, len(sites)+1):
        sieve.budget.check()
        if cap is not None and k > cap:
            return Series(terms, False)
        # Keep the combination iterator lazy. A zero sum kills all supersets.
        n = sum(sieve.count(endpoints + subset) for subset in combinations(sites, k))
        terms.append(n)
        if n == 0:
            break
    return Series(terms, True)


def masks(primes, endpoints, budget):
    """B. One independent residue choice per prime, no local density calls."""
    # Unlike A, include odd sites. The mod 2 transition must remove them.
    interior = [i for i in range(1, endpoints[-1]) if i not in endpoints]
    layers = {(1 << len(interior))-1: 1}
    expected = 1
    for p in primes:
        budget.check()
        grouped = Counter()
        for residue in range(p):
            if any(i % p == residue for i in endpoints):
                continue
            removed = sum(1 << j for j, i in enumerate(interior) if i % p == residue)
            grouped[removed] += 1
        allowed = p - len(set(i % p for i in endpoints))
        assert sum(grouped.values()) == allowed
        expected *= allowed
        budget.classes += allowed
        budget.groups += len(grouped)
        new = Counter()
        for index, (state, weight) in enumerate(layers.items()):
            if index % 256 == 0:
                budget.check()
            for removed, mult in grouped.items():
                budget.transition()
                target = state & ~removed
                if target not in new:
                    budget.active(len(layers) + len(new) + 1)
                new[target] += weight * mult
        assert sum(new.values()) == expected
        budget.layers += 1
        layers = new
    return interior, layers


def histogram(states, mask):
    result = Counter()
    for state, count in states.items():
        result[(state & mask).bit_count()] += count
    return result


def void(hist, c):
    return sum((Box.ratio(n) * (ONE-c).power(k) for k, n in hist.items()), ZERO)


def event(sieve, endpoints, c, cap=None):
    """Compare every computed moment, even when A stops early."""
    with sieve.budget.measure("DP"):
        sites, states = masks(sieve.primes, endpoints, sieve.budget)
    with sieve.budget.measure("IE"):
        a = bonferroni(sieve, endpoints, cap)
    hist = histogram(states, -1)
    for k, term in enumerate(a.terms):
        assert term == sum(n * comb(j, k) for j, n in hist.items())
    if a.closed:
        assert max(hist, default=0) < len(a.terms)
    fixed = hist[0]
    hybrid = void(hist, c)
    bounds_c, bounds_fixed = a.bounds(c), a.bounds(ONE)
    assert bounds_c.overlaps(hybrid) and bounds_fixed.contains(Fraction(fixed))
    if not a.closed:
        assert bounds_c.lo <= hybrid.lo <= hybrid.hi <= bounds_c.hi
    return dict(n=sum(hist.values()), fixed=fixed, hybrid=hybrid, hist=hist,
                sites=sites, states=states, order=len(a.terms)-1, closed=a.closed,
                ie_hybrid=bounds_c, ie_fixed=bounds_fixed)


def reference(sieve, g, h, prev, c):
    """Joint DP supplies both laws, projected past/future voids and site marginals."""
    joint = event(sieve, (0, g, g+h), c, 3 if (g, h) in CAP_THREE else None)
    n = joint["n"]
    assert prev["fixed"] > 0
    k_fixed = Fraction(joint["fixed"], prev["fixed"])
    k = c * joint["hybrid"] / prev["hybrid"]
    cell = dict(g=g, h=h, S=g+h, D=h-g, admissible=bool(n),
                K=k, K_fixed=k_fixed, J2_mass=prev["hybrid"], J3_mass=joint["hybrid"],
                counts=joint["hist"], order=joint["order"], closed=joint["closed"],
                ie_K=c * joint["ie_hybrid"] / prev["ie_hybrid"],
                ie_fixed=joint["ie_fixed"] / prev["ie_fixed"])
    assert cell["ie_K"].overlaps(k) and cell["ie_fixed"].contains(k_fixed)
    if not joint["closed"]:
        assert cell["ie_K"].lo <= k.lo <= k.hi <= cell["ie_K"].hi
    if not n:
        assert k == ZERO and not k_fixed
        return cell

    states = joint["states"]
    bits = [1 << j for j, i in enumerate(joint["sites"]) if i > g]
    future = sum(bits)
    past_void = void(histogram(states, ~future), c)
    future_void = void(histogram(states, future), c)
    singles = [c * Box.ratio(sum(w for s, w in states.items() if s & bit), n)
               for bit in bits]
    mu = sum(singles, ZERO)
    independent = prod((ONE-p for p in singles), start=ONE)
    qf = future_void / Box.ratio(n)
    qfh = joint["hybrid"] / past_void
    update = past_void * Box.ratio(prev["n"], n) / prev["hybrid"]
    pc = joint["hybrid"] * Box.ratio(prev["n"], n) / prev["hybrid"]
    ratio = Box.fraction(Fraction(n, prev["n"]) / sieve.theta)
    assert pc.overlaps(update * qfh)
    assert k.overlaps(RHO * ratio * pc)
    assert k.lo > 0 and k_fixed > 0
    cell.update(R=ratio, P_c=pc, mu=mu, poisson=(-mu).exp(), independent=independent,
                future=qf, conditional_future=qfh, F_history=update,
                exponential=independent.log()+mu, dependence=qf.log()-independent.log(),
                history_future=qfh.log()-qf.log(), history_update=update.log(),
                log_correction=pc.log()+mu,
                fixed=Box.fraction(Fraction(joint["fixed"]*prev["n"], n*prev["fixed"])))
    assert sum((cell[key] for key in COMPONENTS), ZERO).overlaps(cell["log_correction"])
    return cell


COMPONENTS = ("exponential", "dependence", "history_future", "history_update")


def certify_grid(budget, cells, *, histories=None):
    support = EXPANDED if histories is not None else TRIANGLE
    sieve = MeteredSieve(budget, "IE")
    c = RHO / Box.fraction(sieve.theta)
    assert 0 < c.lo < c.hi < SCALE
    for g in sorted({i for i, _ in support}):
        prev = event(sieve, (0, g), c)
        # Retain only the marginal totals and bounds across subsequent DP jobs.
        del prev["states"]
        if histories is not None:
            histories[g] = prev["hist"]
        for i, h in support:
            if i == g:
                cells[g, h] = reference(sieve, g, h, prev, c)
                budget.check()
    for (g, h), cell in cells.items():
        reverse = cells[h, g]
        # Polynomial identity for every c, not just overlapping rounded values.
        assert cell["counts"] == reverse["counts"]
        assert (cell["J2_mass"]*cell["K"]).overlaps(reverse["J2_mass"]*reverse["K"])
    return c


def verify_first_moments(budget, cells, c, kernel):
    """Compare the DP expectation to single-site local products and public CHL2."""
    sieve = MeteredSieve(budget, "moment_check")
    for (g, h), cell in cells.items():
        budget.check()
        triple = (0, g, g+h)
        total = sieve.count(triple)
        assert bool(total) == cell["admissible"]
        if total:
            singles = sum(sieve.count(triple + (g+i,)) for i in range(2, h, 2))
            assert cell["mu"].overlaps(c * Box.ratio(singles, total))
            assert isclose(kernel.omega_path(g, h), cell["mu"].mid, abs_tol=1e-13, rel_tol=0)


def histogram_records(histories, cells):
    """Sparse integer d_j for the final cutoff only, including zero events."""
    for g, hist in sorted(histories.items()):
        yield dict(event="H2", g=g, h=None, counts=dict(sorted(hist.items())))
    for (g, h), cell in cells.items():
        yield dict(event="H3", g=g, h=h, counts=dict(sorted(cell["counts"].items())))
