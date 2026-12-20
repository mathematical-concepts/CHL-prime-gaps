"""AST-019 D08. Fixed shared residues followed by independent site retention."""
from __future__ import annotations

from decimal import Decimal, localcontext
from fractions import Fraction
from math import exp, log, prod

from chl_kernel import CHLKernel

from .comparison import CHL, GAPS, LOG_X, compare_row
from .oracles import LocalSieve, Void


def retention(sieve: LocalSieve, x: int = 10**11) -> Fraction:
    """Numerical c. Keep the rounded logarithm rational throughout the void sums."""
    if x <= 1:
        raise ValueError("x must exceed one")
    with localcontext() as ctx:
        ctx.prec = 50
        c = 1 / (sieve.theta * Fraction(Decimal(x).ln()))
    if c > 1:
        raise ValueError("c > 1: Bernoulli thinning cannot attain this density")
    return c


def void_mass(event: Void, c: Fraction) -> Fraction:
    """Unconditional on retention of the endpoints, in units of wheel shifts."""
    return sum((n * (-c)**k for k, n in enumerate(event.moments)), Fraction())


def hybrid_cell(sieve: LocalSieve, g: int, h: int, c: Fraction) -> dict:
    if not 0 < c <= 1:
        raise ValueError("Retention must be in (0, 1]")
    pair = sieve.pair(g, h)
    n2, n3 = pair.previous.endpoints, pair.both.endpoints
    previous = void_mass(pair.previous, c)
    both = void_mass(pair.both, c)
    v2, v3 = (c**2 * n2 / sieve.period, c**3 * n3 / sieve.period)
    j2, j3 = (c**2 * previous / sieve.period, c**3 * both / sieve.period)
    q2 = j2 / v2 if v2 else None
    data = {
        "g": g, "h": h, "S": g+h, "D": h-g, "c": c, "theta": sieve.theta,
        "V2": v2, "V3": v3, "J2": j2, "J3": j3, "Q2": q2,
        "K": j3 / j2 if j2 else None, "K_fixed": pair.kernel, "fixed": pair.correction,
    }
    if not n3:
        return data

    past = void_mass(pair.history, c)
    q3 = both / n3
    qf = void_mass(pair.future, c) / n3
    qfh = both / past if past else None
    update = past / n3 / q2 if q2 else None
    pc = q3 / q2 if q2 else None
    mu = c * pair.future.mean
    singles = [c * sieve.count((0, g, g+h, i)) / n3 for i in range(g+1, g+h)]
    independent = prod((1-p for p in singles), start=Fraction(1))
    terms = pair.future.moments
    t2 = c**2 * terms[2] / n3 if len(terms) >= 3 else Fraction(0)
    data.update({
        "R": Fraction(n3, n2) / sieve.theta, "Q3": q3, "P_c": pc,
        "mu": mu, "single_sum": sum(singles, Fraction()), "poisson": exp(-float(mu)),
        "T2": t2, "order_ge3": qf - (1 - mu + t2), "independent": independent,
        "future": qf, "conditional_future": qfh, "F_history": update,
    })
    if pc:
        data.update({
            "exponential": log(independent) + float(mu),
            "dependence": log(qf) - log(independent),
            "history_future": log(qfh) - log(qf), "history_update": log(update),
            "log_correction": log(pc) + float(mu),
        })
    return data


def controls(slopes: dict):
    for model in (*CHL, "fixed", "poisson", "independent", "future", "conditional_future"):
        yield model, "neutral", 0, 0.0
    for (model, block), eta in sorted(slopes.items()):
        yield model, "frozen", block, eta
    for model in CHL:
        yield model, "common", 0, -1 / LOG_X


def hybrid_metrics(y: int, cells: dict, slopes: dict) -> tuple[list, list]:
    """Reference is always the hybrid. Use its support even for the fixed comparator."""
    kernel = CHLKernel(Y=y, log_x=LOG_X)
    rows, pairs = [], []
    for g in GAPS:
        row = {h: cells[g, h] for h in GAPS if cells[g, h]["K"]}
        fixed = [h for h, cell in row.items() if cell["K_fixed"]]
        anchor = min(fixed or row)
        for model, mode, block, eta in controls(slopes):
            if model == "fixed" and not fixed:
                continue
            summary, details = compare_row(kernel, row, model, eta, anchor=anchor,
                                           correction="P_c")
            key = {"Y": y, "g": g, "model": model, "mode": mode, "block": block}
            rows.append({**key, **summary})
            pairs.extend({**key, **d} for d in details)
    return rows, pairs
