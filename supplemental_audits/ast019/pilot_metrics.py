"""Certified row metrics for E01, with D08 and public floating-point cross-checks."""
from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import isclose

from chl_kernel import CHLKernel

from .comparison import CHL, LOG_X
from .hybrid import controls, hybrid_cell, retention
from .intervals import Box, HALF, ONE, ZERO
from .pilot import ADDED, COMPONENTS, EXPANDED, RHO, RING, SQUARE, TRIANGLE, MeteredSieve

ORIGINAL_LISTS = (("square", SQUARE), ("triangle", TRIANGLE), ("added", ADDED))
EXTENDED_LISTS = (("square", SQUARE), ("triangle", TRIANGLE),
                  ("expanded", EXPANDED), ("ring", RING))


def weight(cell, model, eta):
    if model == "hybrid":
        return cell["R"] * cell["P_c"]
    if model in CHL:
        exponent = eta * Box.ratio(cell["h"])
        if model == "CHL2":
            exponent = exponent - cell["mu"]
        return cell["R"] * exponent.exp()
    return cell["R"] * cell[model]


def normalize(weights):
    total = sum(weights.values(), ZERO)
    if total.lo <= 0:
        raise ValueError("No certified positive row mass")
    return {h: ONE if len(weights) == 1 else w / total for h, w in weights.items()}


def checked(interval, digits=8):
    assert interval.hi - interval.lo <= 10**(24-digits)
    return interval


def regress_square(budget, cells):
    """Run the unchanged D08 evaluator on the original 36 pairs only."""
    sieve = MeteredSieve(budget, "D08")
    c = retention(sieve)
    for g, h in SQUARE:
        old = hybrid_cell(sieve, g, h, c)
        new = cells[g, h]
        assert old["K_fixed"] == new["K_fixed"]
        assert new["K"].contains(old["K"])
        if new["admissible"]:
            for key in ("R", "mu", "P_c", "future", "conditional_future", "F_history",
                        "independent"):
                assert new[key].contains(old[key])
        budget.check()


def public_kernel(budget):
    kernel = CHLKernel(Y=47, log_x=LOG_X)
    original = kernel.series.log_singular

    def track(offsets):
        budget.charge("CHL_including_cache_hits")
        return original(offsets)

    kernel.series.log_singular = track
    return kernel


def comparison(budget, cells, slopes, rows, pairs, *, supports=ORIGINAL_LISTS):
    kernel = public_kernel(budget)
    for name, support in supports:
        flows = {}
        for g in sorted({i for i, _ in support}):
            budget.check()
            full = {h: cells[g, h] for i, h in support if i == g}
            row = {h: v for h, v in full.items() if v["admissible"]}
            if not row:
                # The conditioning gap is feasible, but the mask has zero mass.
                assert all(x["K"] == ZERO and x["K_fixed"] == 0 for x in full.values())
                for model, mode, block, slope in controls(slopes):
                    rows.append(dict(support=name, g=g, model=model, mode=mode, block=block,
                                     candidates=len(full), admitted=0, structural=len(full),
                                     unresolved=0, retained=ZERO, outside=ONE,
                                     fixed_retained=ZERO, fixed_outside=ONE))
                continue
            anchor = min(row)
            mass = checked(sum((x["K"] for x in row.values()), ZERO))
            outside = checked(ONE-mass, 6)
            fixed_mass = sum(x["K_fixed"] for x in row.values())
            assert outside.lo >= 0 and 0 < fixed_mass <= 1
            base = {h: weight(x, "hybrid", ZERO) for h, x in row.items()}
            ref = normalize(base)
            marginal = sum((x["J3_mass"] for x in row.values()), ZERO)
            for h, x in row.items():
                assert ref[h].overlaps(x["K"] / mass)
                flows[g, h] = marginal * ref[h]
            for model, mode, block, slope in controls(slopes):
                budget.check()
                eta = -RHO if mode == "common" else Box.fraction(Fraction(slope))
                key = dict(support=name, g=g, model=model, mode=mode, block=block)
                raw = {h: weight(x, model, eta) for h, x in row.items()}
                pred = normalize(raw)
                shift = (sum(base.values(), ZERO) / sum(raw.values(), ZERO)).log()
                if model in CHL:
                    public = kernel.normalized_distribution(
                        g, row, model="chl1" if model == "CHL1" else "chl2_path", eta=slope)
                assert sum(pred.values(), ZERO).contains(Fraction(1))
                tv = kl_f = kl_r = odds_max = gap = mean = ZERO
                for h, x in row.items():
                    p, q = checked(pred[h]), checked(ref[h])
                    if model in CHL:
                        assert isclose(public[h], p.mid, rel_tol=1e-12, abs_tol=1e-15)
                    elif model == "fixed":
                        assert p.contains(x["K_fixed"] / fixed_mass)
                    delta = p-q
                    odds = ZERO if h == anchor else p/pred[anchor] - q/ref[anchor]
                    odds_max = Box(max(odds_max.lo, abs(odds).lo), max(odds_max.hi, abs(odds).hi))
                    log_ratio = (p/q).log()
                    raw_log = (raw[h]/base[h]).log()
                    assert log_ratio.overlaps(raw_log + shift)
                    tv = tv + HALF * abs(delta)
                    kl_f = kl_f - q*log_ratio
                    kl_r = kl_r + p*log_ratio
                    gap = gap + Box.ratio(h)*delta
                    mean = mean + Box.ratio(h)*q
                    pairs.append(dict(**key, h=h, S=g+h, D=h-g, anchor=anchor,
                                      new=int((g, h) in (RING if name in ("expanded", "ring")
                                                         else ADDED)), p=p, ref_p=q, p_error=delta,
                                      raw=raw[h], ref_raw=base[h], odds_error=odds,
                                      raw_log=raw_log, normalized_log=log_ratio))
                if len(row) == 1:
                    tv = kl_f = kl_r = gap = ZERO
                rows.append(dict(**key, eta=eta, candidates=len(full), admitted=len(row),
                                 structural=len(full)-len(row), unresolved=0,
                                 retained=mass, outside=outside,
                                 fixed_retained=Box.fraction(fixed_mass),
                                 fixed_outside=Box.fraction(1-fixed_mass),
                                 tv=checked(tv, 6), kl_forward=kl_f, kl_reverse=kl_r,
                                 gap_error=gap, ref_mean=mean, odds_max=odds_max,
                                 normalization=shift))
        for (g, h), flow in flows.items():
            assert flow.overlaps(flows[h, g])


def verify_support_changes(budget, rows, pairs):
    """Check all shared cells and all unordered pairs of common positive successors."""
    grouped = defaultdict(dict)
    for p in pairs:
        key = p["support"], p["g"], p["model"], p["mode"], p["block"]
        grouped[key][p["h"]] = p
    shifts = {(x["support"], x["g"], x["model"], x["mode"], x["block"]): x["normalization"]
              for x in rows if x["admitted"]}
    for (small, g, model, mode, block), old in grouped.items():
        targets = {"square": ("triangle", "expanded"), "triangle": ("expanded",),
                   "ring": ("expanded",), "expanded": ()}
        key = g, model, mode, block
        for large in targets[small]:
            budget.check()
            new = grouped[(large, *key)]
            assert old.keys() <= new.keys()
            change = shifts[(large, *key)] - shifts[(small, *key)]
            for h, earlier in old.items():
                later = new[h]
                for field in ("raw", "ref_raw", "raw_log"):
                    assert earlier[field] == later[field]
                assert (later["normalized_log"] - earlier["normalized_log"]).overlaps(change)
            for i, j in combinations(old, 2):
                for probability, weight_field in (("p", "raw"), ("ref_p", "ref_raw")):
                    ratio = old[i][weight_field] / old[j][weight_field]
                    for current in (old, new):
                        assert (current[i][probability] / current[j][probability]).overlaps(ratio)
            yield dict(before=small, after=large, g=g, model=model, mode=mode, block=block,
                       shared=len(old), odds_checks=len(old)*(len(old)-1)//2, shift_delta=change)


def record(values):
    """Outward decimal intervals. No serializing midpoint approximations as exact."""
    result = {}
    for key, value in values.items():
        if isinstance(value, Box):
            result[key+"_lo"], result[key+"_hi"] = value.text()
        else:
            result[key] = value
    return result


def factor_record(cell):
    values = {k: v for k, v in cell.items() if k not in ("counts", "J2_mass", "J3_mass")}
    checked(cell["K"])
    return record(values)


def projections(cells, pairs, support="triangle"):
    """Unweighted diagnostics on the triangle. Retain the same row normalizers."""
    sample = [p for p in pairs if p["support"] == support
              and p["mode"] == "neutral" and p["model"] == "CHL2"]
    for axis in ("g", "h", "S", "D"):
        for value in sorted({p[axis] for p in sample}):
            group = [p for p in sample if p[axis] == value]
            obs = [cells[p["g"], p["h"]] for p in group]
            count = Box.ratio(len(group))
            out = {"axis": axis, "value": value, "n": len(group)}
            for key in (*COMPONENTS, "log_correction"):
                out[key] = sum((abs(x[key]) for x in obs), ZERO) / count
            for key in ("normalized_log", "p_error"):
                out[key] = sum((abs(x[key]) for x in group), ZERO) / count
            yield out


def certificate_appendix(cells, rows, pairs, *, expanded=False):
    """A compact, round-trip checkable summary of the certified enclosures."""
    def rounded(x):
        # Print the nearest 10-place value, verifying both exact ticks against it.
        value = f"{x.mid:.10f}"
        tick = Fraction(value) * 10**24
        assert tick - 10**14 <= x.lo <= x.hi <= tick + 10**14
        return value

    def table(headers, data):
        yield "| " + " | ".join(headers) + " |"
        yield "|" + "---:|" * len(headers)
        for row in data:
            yield "| " + " | ".join(str(x) for x in row) + " |"

    focus = "expanded" if expanded else "triangle"
    phase = "E01b" if expanded else "E01"
    neutral = {(p["g"], p["h"], p["model"]): p for p in pairs
               if p["support"] == focus and p["mode"] == "neutral"}
    yield f"# AST-019 · {phase} pair and row certificates"
    yield ""
    yield f"See the [{phase} report](AST_019_{phase}.md) for definitions and scope. Each displayed decimal"
    yield "encloses its target within **±0.0000000001**. Intersect probability bounds with [0,1]."
    yield "Integer counts and structural zeros are exact. All normalized columns use the full"
    yield "triangle row at zero tilt. The last column distinguishes full inclusion–exclusion (A),"
    yield "order-three bounds (B3) and forbidden triples (Z). Every final cell uses the mask DP."
    yield ""
    yield "## Ordered pairs"
    yield ""
    yield "K is the absolute hybrid probability. F is the absolute fixed probability."
    yield "The remaining four probabilities are normalized. The grid includes every even pair"
    yield f"with positive gaps and sum at most {40 if expanded else 32}. No cells are unresolved."
    if expanded:
        yield "A dash denotes undefined normalization on an empty row. Absolute probabilities remain defined."
    yield ""
    data = []
    empty = {r["g"] for r in rows if r["support"] == focus and not r["admitted"]}
    for (g, h), x in cells.items():
        if not x["admissible"]:
            data.append([g, h, 0, 0, *(["-" if g in empty else 0]*4), "Z"])
            continue
        model = neutral[g, h, "CHL2"]
        values = (x["K"], Box.fraction(x["K_fixed"]), model["ref_p"], neutral[g, h, "fixed"]["p"],
                  neutral[g, h, "CHL1"]["p"], model["p"])
        data.append([g, h, *map(rounded, values), "A" if x["closed"] else "B3"])
    yield from table(("g", "h", "K", "F", "Hybrid", "Fixed", "CHL1", "CHL2", "IE"), data)
    yield ""
    yield "## Restricted CHL2 rows"
    yield ""
    yield "Kept and Out concern absolute hybrid mass. F out is the fixed tail."
    yield "Forward KL goes from hybrid to CHL2. Gap is the signed expectation difference"
    yield "CHL2 minus hybrid. Odds is the maximum absolute anchored odds difference."
    yield ""
    data = []
    for row in rows:
        if (row["support"], row["model"], row["mode"]) == (focus, "CHL2", "neutral"):
            cols = ("retained", "outside", "fixed_outside", "tv", "kl_forward", "kl_reverse",
                    "gap_error", "odds_max")
            data.append([row["g"], row["candidates"], row["admitted"], row["structural"],
                         *[rounded(row[k]) if k in row else "-" for k in cols]])
    yield from table(("g", "N", "Admitted", "Zeros", "Kept", "Out", "F out", "TV",
                      "Forward", "Reverse", "Gap", "Odds"), data)
    yield ""
    yield "## Mean absolute components by coordinate"
    yield ""
    yield "For each axis these are marginal means over admitted cells. The first four terms are"
    yield "the absolute log contributions. Raw and Norm are absolute log errors before and"
    yield "after normalization. The final column is absolute probability error."
    yield ""
    data = []
    for x in projections(cells, pairs, focus):
        keys = (*COMPONENTS, "log_correction", "normalized_log", "p_error")
        data.append([x["axis"], x["value"], x["n"], *[rounded(x[k]) for k in keys]])
    yield from table(("Axis", "Value", "n", "Exp", "Dependence", "History future",
                      "Update", "Raw", "Norm", "Prob"), data)
