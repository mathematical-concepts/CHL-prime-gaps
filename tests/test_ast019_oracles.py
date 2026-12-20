"""D01. Exact comparisons first, floating point only for the public CHL interface."""
from fractions import Fraction
from itertools import product
from math import comb, exp, log, prod
from time import perf_counter

import pytest

from chl_kernel import CHLKernel
from supplemental_audits.ast019.oracles import LocalSieve, Void, Wheel


def check_bounds(event: Void, direct: int) -> None:
    assert event.empty == direct
    if not event.endpoints:
        assert event.probability is event.bounds(1) is None
        return
    target = Fraction(direct, event.endpoints)
    assert event.probability == target
    lo, hi = Fraction(0), Fraction(1)
    partial = 0
    for order, term in enumerate(event.moments):
        partial += (-1)**order * term
        if order % 2:
            assert partial <= direct
        else:
            assert partial >= direct
        lower, upper = event.bounds(order)
        assert lo <= lower <= target <= upper <= hi
        lo, hi = lower, upper
    assert lo == hi == target


def check_history(a: Wheel, g: int, h: int, pair) -> None:
    """Directly count interiors, without local products or subset enumeration."""
    past_empty = 0
    histogram = [0] * h
    for start in a.units:
        if (start + g) % a.period not in a.units or (start + g + h) % a.period not in a.units:
            continue
        past_empty += all((start + j) % a.period not in a.units for j in range(1, g))
        n = sum((start + g + j) % a.period in a.units for j in range(1, h))
        histogram[n] += 1
    check_bounds(pair.history, past_empty)
    check_bounds(pair.future, histogram[0])
    for k in range(h):
        expected = sum(freq * comb(n, k) for n, freq in enumerate(histogram))
        assert expected == (pair.future.moments[k] if k < len(pair.future.moments) else 0)
    if past_empty and a.count[g]:
        update = Fraction(past_empty, sum(histogram)) / pair.previous.probability
        assert pair.correction == update * Fraction(a.joint[g, h], past_empty)


@pytest.mark.parametrize("cutoff,period,size,max_gap", [
    (2, 2, 1, 2), (3, 6, 2, 4), (5, 30, 8, 6),
    (7, 210, 48, 10), (11, 2310, 480, 14), (13, 30030, 5760, 22),
])
def test_wheel_vs_inclusion(cutoff, period, size, max_gap):
    start = perf_counter()
    a, b = Wheel(cutoff), LocalSieve(cutoff)
    assert a.period == b.period == period
    assert max(a.gaps) == max_gap
    assert sum(a.gaps) == period
    assert sum(a.joint.values()) == len(a.units) == size
    assert b.theta == Fraction(size, period)
    gaps = range(2, max_gap + 1, 2)
    assert set(a.count) <= set(gaps)
    exact = {(g, h): b.pair(g, h) for g, h in product(gaps, repeat=2)}
    for (g, h), pair in exact.items():
        assert pair.previous.endpoints == a.endpoint_count(g)
        assert pair.both.endpoints == a.endpoint_count(g, g + h)
        check_bounds(pair.previous, a.count[g])
        check_bounds(pair.both, a.joint[g, h])
        check_history(a, g, h, pair)
        assert pair.kernel == a.kernel(g, h)
        if pair.correction is not None:
            endpoint = Fraction(pair.both.endpoints, pair.previous.endpoints)
            assert pair.kernel == endpoint * pair.correction
        assert a.joint[g, h] == a.joint[h, g]
        assert pair.both.empty == exact[h, g].both.empty
        if a.count[g] and a.count[h]:
            assert Fraction(a.count[g], size) * pair.kernel == (
                Fraction(a.count[h], size) * exact[h, g].kernel
            )
    for g in gaps:
        if a.count[g]:
            assert sum(exact[g, h].kernel for h in gaps) == 1
        else:
            assert all(exact[g, h].kernel is None for h in gaps)
    impossible = sum(not pair.both.endpoints for pair in exact.values())
    print(f"Y={cutoff} M={period} units={size} max_gap={max_gap} "
          f"tested={len(exact)} positive={len(a.joint)} inadmissible={impossible} "
          f"seconds={perf_counter()-start:.4f}")


def test_undefined_is_distinct_from_zero():
    b = LocalSieve(5)
    assert b.count(()) == b.period
    assert b.void((0, 0), ()).probability == 1
    assert b.void((0,), (0,)).probability == 0
    assert b.void((0,), (2, 2)) == b.void((0,), (2,))
    assert b.pair(3, 2).previous.probability is None
    assert b.pair(3, 2).kernel is None
    # Admissible previous endpoints, but the preceding gap is impossible.
    assert b.pair(10, 2).previous.probability == 0
    assert b.pair(10, 2).kernel is None
    # An inadmissible triple on a feasible row.
    forbidden = b.pair(2, 2)
    assert forbidden.kernel == 0
    assert forbidden.both.probability is forbidden.correction is None
    # Admissible triple but impossible joint void.
    blocked = b.pair(6, 6)
    assert blocked.kernel == blocked.correction == 0
    assert b.pair(2, 3).kernel == 0
    assert Wheel(2).kernel(2, 2) == 1
    assert Wheel(2).kernel(4, 2) is None
    with pytest.raises(ValueError):
        b.pair(0, 2)
    with pytest.raises(ValueError):
        b.pair(26, 26)
    with pytest.raises(ValueError):
        Wheel(17)


def test_c05_production_cutoff():
    # Closed-form local factors from Phase C. No wheel at 47.
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
    a = prod(Fraction(p-3, p-2) for p in primes)
    b = prod(Fraction(p-4, p-3) for p in primes)
    sieve = LocalSieve(47)
    assert sieve.theta == Fraction(1605264998400, 11573306655157)
    kernel = CHLKernel(Y=47, log_x=log(10**11))
    scale = 1 / (kernel.log_x * float(sieve.theta))
    cases = {
        (6, 2): (1-a, 1-b, 0),
        (6, 4): (1-a, 1-4*b/3, 0),
        (2, 4): (1, 1, 0),
        (2, 6): (1, 1-b, b),
    }
    for (g, h), (q2, q3, mu) in cases.items():
        cell = sieve.pair(g, h)
        assert cell.previous.probability == q2
        assert cell.both.probability == q3
        assert cell.future.mean == mu
        assert cell.correction == Fraction(q3) / q2
        endpoint = Fraction(cell.both.endpoints, cell.previous.endpoints)
        assert cell.kernel == endpoint * cell.correction
        assert exp(kernel.log_R(g, h)) == pytest.approx(float(endpoint / sieve.theta), rel=1e-13)
        assert kernel.omega_path(g, h) == pytest.approx(scale * float(mu), abs=1e-14)
        print(f"C05 {g},{h}: q2={q2} q3={q3} mu={mu} P={float(cell.correction):.10f} "
              f"K={cell.kernel} ({float(cell.kernel):.10f})")
    assert sieve.pair(6, 2).correction > 1
    eta6 = log((1-4*b/3)/(1-b))/2
    for model, c in [("chl1", 0), ("chl2_path", scale)]:
        eta2 = (log(1-b) + c * float(b))/2
        assert eta6 > eta2
        for g, low, high, eta in [(6, 2, 4, eta6), (2, 4, 6, eta2)]:
            odds = sieve.pair(g, high).kernel / sieve.pair(g, low).kernel
            row = kernel.normalized_distribution(g, [low, high], model=model, eta=eta)
            assert row[high] / row[low] == pytest.approx(float(odds), rel=1e-13)
        print(f"{model} required eta6={eta6:.10f} eta2={eta2:.10f}")
