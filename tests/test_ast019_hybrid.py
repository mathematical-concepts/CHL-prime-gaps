"""D08 independent finite windows and analytic odds. No DS1 inputs."""
from fractions import Fraction
from itertools import product
from math import log, prod

import pytest

from chl_kernel import CHLKernel
from supplemental_audits.ast019.comparison import GAPS, LOG_X
from supplemental_audits.ast019.hybrid import hybrid_cell, retention
from supplemental_audits.ast019.oracles import LocalSieve, Wheel


def enumerate_window(wheel: Wheel, g: int, h: int, c: Fraction):
    """Enumerate coin outcomes on actual sites, including repeated wheel residues."""
    a, b = c.numerator, c.denominator
    width = g+h+1
    v2 = v3 = j2 = j3 = first = history = future = configs = 0
    for start in wheel.units:
        if (start+g) % wheel.period not in wheel.units:
            continue
        sites = [i for i in range(width) if (start+i) % wheel.period in wheel.units]
        n = len(sites)
        weights = [a**k * (b-a)**(n-k) * b**(width-n) for k in range(n+1)]
        # Other translates or deleted pair endpoints contribute zero to all events.
        total = 0
        for bits in product((0, 1), repeat=n):
            configs += 1
            keep = {i for i, bit in zip(sites, bits) if bit}
            w = weights[len(keep)]
            total += w
            if 0 not in keep or g not in keep:
                continue
            v2 += w
            past_empty = not any(0 < i < g for i in keep)
            j2 += w * past_empty
            if g+h in keep:
                v3 += w
                count = sum(g < i < g+h for i in keep)
                first += w * count
                history += w * past_empty
                future += w * (count == 0)
                j3 += w * (past_empty and count == 0)
        assert total == b**width
    denom = wheel.period * b**width
    return {
        "V2": Fraction(v2, denom), "V3": Fraction(v3, denom),
        "J2": Fraction(j2, denom), "J3": Fraction(j3, denom),
        "K": Fraction(j3, j2) if j2 else None,
        "mu": Fraction(first, v3) if v3 else None,
        "future": Fraction(future, v3) if v3 else None,
        "conditional_future": Fraction(j3, history) if history else None,
        "F_history": Fraction(history * v2, v3 * j2) if v3 and j2 else None,
    }, configs


@pytest.mark.parametrize("y", [2, 3, 5, 7, 11, 13])
def test_rational_windows(y):
    wheel, sieve = Wheel(y), LocalSieve(y)
    c = Fraction(1, 3)
    configurations = 0
    for g, h in product(GAPS, repeat=2):
        direct, count = enumerate_window(wheel, g, h, c)
        configurations += count
        cell = hybrid_cell(sieve, g, h, c)
        assert all(cell.get(k) == v for k, v in direct.items())
        original = hybrid_cell(sieve, g, h, Fraction(1))
        assert original["K"] == wheel.kernel(g, h)
        assert original.get("P_c") == original["fixed"]
        assert original["J3"] == Fraction(wheel.joint[g, h], wheel.period)
    print(f"Y={y} exact coin configurations={configurations}")


def test_hybrid_boundaries():
    sieve = LocalSieve(5)
    half = Fraction(1, 2)
    assert hybrid_cell(sieve, 3, 2, half)["K"] is None
    assert hybrid_cell(sieve, 2, 2, half)["K"] == 0
    assert hybrid_cell(sieve, 2, 4, half)["Q2"] == 1
    assert hybrid_cell(sieve, 6, 2, half)["future"] == 1
    assert hybrid_cell(sieve, 6, 6, half)["K"] > 0
    assert hybrid_cell(sieve, 6, 6, Fraction(1))["K"] == 0
    assert hybrid_cell(sieve, 10, 2, half)["J2"] > 0
    assert hybrid_cell(sieve, 10, 2, Fraction(1))["K"] is None
    for bad in (Fraction(0), Fraction(2)):
        with pytest.raises(ValueError):
            hybrid_cell(sieve, 2, 4, bad)
    with pytest.raises(ValueError, match="c > 1"):
        retention(sieve, 2)
    # Geometric gaps on the even lattice. Strong cancellation near c=1.
    for c in (Fraction(1, 10**12), 1-Fraction(1, 10**12)):
        cell = hybrid_cell(LocalSieve(2), 12, 12, c)
        assert cell["K"] == c * (1-c)**5 > 0
        assert cell["Q3"] == (1-c)**10
        assert cell["P_c"] == (1-c)**5


def test_hybrid_memory():
    # For Y=3 the four endpoints required by the word (2,6,2) cover all
    # classes mod 3, despite both adjacent pairs having positive probability.
    sieve = LocalSieve(3)
    c = Fraction(1, 3)
    assert hybrid_cell(sieve, 2, 6, c)["J3"] > 0
    assert hybrid_cell(sieve, 6, 2, c)["K"] == c/2
    assert sieve.count((0, 2, 8, 10)) == 0


def test_density_matched_c05():
    sieve = LocalSieve(47)
    c = retention(sieve)
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
    a = c * prod(Fraction(p-3, p-2) for p in primes)
    b = c * prod(Fraction(p-4, p-3) for p in primes)
    cases = {(6, 2): (1-a, 1-b, 0), (6, 4): (1-a, 1-4*b/3, 0),
             (2, 4): (1, 1, 0), (2, 6): (1, 1-b, b)}
    cells = {}
    for pair, (q2, q3, mu) in cases.items():
        cell = cells[pair] = hybrid_cell(sieve, *pair, c)
        assert (cell["Q2"], cell["Q3"], cell["mu"]) == (q2, q3, mu)
        assert cell["P_c"] == Fraction(q3) / q2
    assert cells[6, 2]["P_c"] > 1
    eta6 = log((1-4*b/3)/(1-b))/2
    kernel = CHLKernel(Y=47, log_x=LOG_X)
    assert log(1-b)/2 < eta6 < (log(1-b) + float(b))/2
    for model, extra in [("chl1", 0), ("chl2_path", float(b))]:
        eta2 = (log(1-b) + extra)/2
        for g, low, high, eta in [(6, 2, 4, eta6), (2, 4, 6, eta2)]:
            row = kernel.normalized_distribution(g, [low, high], model=model, eta=eta)
            odds = cells[g, high]["K"] / cells[g, low]["K"]
            assert row[high]/row[low] == pytest.approx(float(odds), rel=1e-13)
        print(f"{model}: eta6={eta6:.12f} eta2={eta2:.12f}")
