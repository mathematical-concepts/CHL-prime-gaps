"""AST-019 D02-D06. Small fixed-sieve comparisons, invoked by the pytest suite."""
from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import exp, fsum, inf, log, prod

from chl_kernel import CHLKernel

from .oracles import LocalSieve, Pair

CUTOFFS = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
GAPS = tuple(range(2, 13, 2))
LOG_X = log(10**11)
CHL = ("CHL1", "CHL2")
DIAGNOSTICS = ("poisson", "independent", "future", "conditional_future")


def local_factors(sieve: LocalSieve, cell: Pair, g: int, h: int) -> dict:
    """Decompose correction factors, retaining undefined conditionals as None."""
    count3 = cell.both.endpoints
    q2, q3 = cell.previous.probability, cell.both.probability
    mu = cell.future.mean
    qf = cell.future.probability
    history = cell.history.probability
    qfh = (Fraction(cell.both.empty, cell.history.empty)
           if cell.history.empty else None)
    update = history / q2 if history is not None and q2 else None
    data = {
        "g": g, "h": h, "S": g+h, "D": h-g, "C_g": cell.previous.empty,
        "C_gh": cell.both.empty, "V2": Fraction(cell.previous.endpoints, sieve.period),
        "V3": Fraction(count3, sieve.period), "Q2": q2, "Q3": q3,
        "K": cell.kernel, "P_BFT": cell.correction,
        "mu_future": mu, "future": qf, "conditional_future": qfh, "F_history": update,
    }
    if not count3:
        return data

    # Conditional single-site probabilities preserve the local-density scale.
    singles = [Fraction(sieve.count((0, g, g + h, g + u)), count3)
               for u in range(2, h, 2)]
    independent = prod((1-p for p in singles), start=Fraction(1))
    terms = cell.future.moments
    t2 = Fraction(terms[2], count3) if len(terms) >= 3 else Fraction(0)
    omega = float(mu) / (LOG_X * float(sieve.theta))
    data.update({
        "R": Fraction(count3, cell.previous.endpoints) / sieve.theta,
        "omega": omega, "P_CHL2": exp(-omega), "poisson": exp(-float(mu)),
        "independent": independent, "mu_shift": omega - float(mu),
        "T2": t2, "order_ge3": qf - (1 - mu + t2),
        "joint_minus_independent": qf - independent,
        "future_history_shift": qfh - qf if qfh is not None else None,
    })
    if cell.correction:
        # Successive differences telescope to log(P_BFT / P_CHL2).
        data.update({
            "scale": omega - float(mu),
            "exponential": log(independent) + float(mu),
            "dependence": log(qf) - log(independent),
            "history_future": log(qfh) - log(qf),
            "history_update": log(update),
            "log_correction": log(cell.correction) + omega,
        })
    return data


def kl(p: dict, q: dict) -> float:
    if any(p[i] and not q[i] for i in p):
        return inf
    return fsum(p[i] * log(p[i] / q[i]) for i in p if p[i])


def errors(value: float, reference: float, prefix: str) -> dict:
    delta = value - reference
    return {
        prefix + "_error": delta,
        prefix + "_abs": abs(delta),
        prefix + "_relative_abs": abs(delta) / reference if reference else None,
        prefix + "_log_ratio": log(value / reference) if value and reference else None,
    }


def compare_row(kernel: CHLKernel, cells: dict, model: str, eta: float,
                *, anchor: int | None = None, correction: str = "P_BFT") -> tuple[dict, list]:
    """Compare on a single supplied row. Reference weights omit the constant theta."""
    g = next(iter(cells.values()))["g"]
    outside = 1 - sum(c["K"] for c in cells.values())
    reference = {h: float(c["K"] / (1 - outside)) for h, c in cells.items()}
    raw_ref = {h: float(c["R"] * c[correction]) for h, c in cells.items()}
    if model in CHL:
        name = "chl1" if model == "CHL1" else "chl2_path"
        log_weight = kernel.log_weight_chl1 if model == "CHL1" else kernel.log_weight_chl2_path
        raw = {h: exp(log_weight(g, h, eta)) for h in cells}
        predicted = kernel.normalized_distribution(g, cells, model=name, eta=eta)
    else:
        raw = {h: float(c["R"] * c[model]) for h, c in cells.items()}
        total = fsum(raw.values())
        predicted = {h: weight / total for h, weight in raw.items()}

    # A fixed wheel can assign zero mass to the first hybrid candidate.
    if anchor is None:
        anchor = min(h for h in reference if reference[h] and predicted[h])
    rows = []
    for h, c in cells.items():
        ref_odds = reference[h] / reference[anchor]
        odds = predicted[h] / predicted[anchor]
        rows.append({
            "h": h, "S": g+h, "D": h-g, "anchor": anchor,
            "ref_raw": raw_ref[h], "raw": raw[h], "ref_p": reference[h], "p": predicted[h],
            "odds_error": odds - ref_odds,
            **errors(raw[h], raw_ref[h], "raw"),
            **errors(predicted[h], reference[h], "p"),
        })
    return {
        "eta": eta, "size": len(cells), "outside": outside,
        "tv": 0.5 * fsum(row["p_abs"] for row in rows),
        "kl_exact_model": kl(reference, predicted),
        "kl_model_exact": kl(predicted, reference),
        "mean_exact": fsum(h * reference[h] for h in cells),
        "mean_error": fsum(h * (predicted[h]-reference[h]) for h in cells),
        "unsupported_mass": fsum(predicted[h] for h in cells if not reference[h]),
        "log_normalization": log(fsum(raw_ref.values()) / fsum(raw.values())),
    }, rows


def compare(cutoff: int, factors: dict, frozen: dict) -> tuple[list, list]:
    """Return row and pair metrics. Frozen slopes are supplied externally, never fitted."""
    kernel = CHLKernel(Y=cutoff, log_x=LOG_X)
    masses = {g: sum(factors[g, h]["C_gh"] for h in GAPS) for g in GAPS}
    total = sum(masses.values())
    marginals = {g: Fraction(n, total) for g, n in masses.items()}
    rows, entries = [], []
    for support in ("positive", "endpoints"):
        models = {(model, 0): 0.0 for model in CHL}
        if support == "positive":
            models.update({(model, 0): 0.0 for model in DIAGNOSTICS})
        models.update(frozen)
        for (model, block), eta in models.items():
            flows = {}
            group = []
            for g in GAPS:
                if not masses[g]:
                    continue
                cells = {h: factors[g, h] for h in GAPS if factors[g, h]["V3"]
                         and (support == "endpoints" or factors[g, h]["C_gh"])}
                summary, pairs = compare_row(kernel, cells, model, eta)
                key = {"Y": cutoff, "support": support, "model": model, "block": block, "g": g}
                group.append({**key, **summary})
                for pair in pairs:
                    flows[g, pair["h"]] = float(marginals[g]) * pair["p"]
                    entries.append({**key, **pair})
            for row in group:
                g = row["g"]
                row["balance_max"] = max(abs(flows.get((g, h), 0) - flows.get((h, g), 0))
                                         for h in GAPS)
            rows.extend(group)
    return rows, entries


def grid(cutoff: int) -> dict:
    sieve = LocalSieve(cutoff)
    return {(g, h): local_factors(sieve, sieve.pair(g, h), g, h)
            for g, h in product(GAPS, repeat=2)}
