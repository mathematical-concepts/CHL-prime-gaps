"""E02 paired restricted losses and circular bootstrap with outward bounds."""
from __future__ import annotations

import numpy as np

from .intervals import Box, ONE, SCALE, ZERO
from .validation import MODELS

DESIGNS = ((5, 190840), (1, 190841), (10, 190842))
REPS = 20_000
LN2 = Box.ratio(2).log()


def average(total, n):
    return Box(total.lo//n, -(-total.hi//n))


def losses(models, cells):
    weights = {k: int(cells[k]) for k in models["hybrid"]}
    n = sum(weights.values())
    assert n == int(cells.sum())
    scores, sums = {}, {}
    if not n:
        return {}, (ZERO, ZERO)
    for m in MODELS:
        law = models[m]
        assert law.keys() == weights.keys()
        total, predicted = ZERO, ZERO
        for (g, h), p in law.items():
            if p.lo <= 0:
                raise ArithmeticError(f"Zero or unresolved mass {m} {g} {h}, count {weights[g,h]}")
            total = total - p.log() * Box.ratio(weights[g, h])
            predicted = predicted + p * Box.ratio(h*int(cells[g].sum()))
        sums[m] = total
        mean = average(total, n)
        actual = sum(h*w for (_, h), w in weights.items())
        scores[m] = dict(nats=mean.text(18), bits=(mean/LN2).text(18),
                         error_h=average(predicted-Box.ratio(actual), n).text(18))
    return scores, (sums["CHL2"]-sums["CHL1"], sums["CHL2"]-sums["hybrid"])


def paired(groups):
    n = sum(row[0] for row in groups)
    if not n:
        return None
    return tuple(average(sum((row[j] for row in groups), ZERO), n) for j in (1, 2))


def percentile(samples, numerator):
    """Enclose the linearly interpolated quantile at numerator / 80."""
    k, r = divmod((len(samples)-1)*numerator, 80)
    ends = []
    for side in ("lo", "hi"):
        ordered = sorted(getattr(x, side) for x in samples)
        ends.append((80-r)*ordered[k]+r*ordered[k+1])
    return Box(ends[0]//80, -(-ends[1]//80))


def bootstrap(groups, length, seed, check):
    assert len(groups) == 50 and 50 % length == 0
    circular = groups + groups
    windows = []
    for b in range(50):
        chunk = circular[b:b+length]
        windows.append((sum(row[0] for row in chunk),
                        *(sum((row[j] for row in chunk), ZERO) for j in (1, 2))))
    rng = np.random.Generator(np.random.PCG64(seed))
    starts = rng.integers(0, 50, (REPS, 50//length), dtype=np.int64)
    draws = [[], []]
    missing = 0
    for i, indices in enumerate(starts):
        if i % 500 == 0:
            check()
        sample = paired([windows[b] for b in indices])
        if sample is None:
            missing += 1
        else:
            for column, value in zip(draws, sample, strict=True):
                column.append(value)
    result = dict(length=length, seed=seed, replicates=REPS, missing=missing)
    if not missing:
        for j, samples in enumerate(draws, 1):
            lower, upper = percentile(samples, 1), percentile(samples, 79)
            result[f"P{j}"] = dict(lower=lower.text(18), upper=upper.text(18),
                                   direction=int(lower.lo > 0) - int(upper.hi < 0))
    return result


def inference(groups, check):
    designs = [bootstrap(groups, length, seed, check) for length, seed in DESIGNS]
    informative = sum(n > 0 for n, *_ in groups)
    result = dict(designs=designs, informative=informative)
    ok = informative >= 40 and all(d["missing"] == 0 for d in designs)
    pooled = paired(groups)
    if pooled is None:
        return dict(**result, descriptive_only=True)
    for i, delta in enumerate(pooled):
        name = f"P{i+1}"
        signs = {d[name]["direction"] for d in designs if name in d}
        if {-1, 1} <= signs or delta.hi-delta.lo >= SCALE//10**8:
            ok = False
        rates = [row[i+1].mid/row[0] if row[0] else None for row in groups]
        lag = None
        if None not in rates and np.std(rates[:-1]) and np.std(rates[1:]):
            lag = float(np.corrcoef(rates[:-1], rates[1:])[0, 1])
        halves = [paired(groups[:25]), paired(groups[25:])]
        result[name] = dict(nats=delta.text(18), bits=(delta/LN2).text(18),
                            lag_one=lag, halves=[v[i].text(18) if v else None for v in halves])
    result["descriptive_only"] = not ok
    return result


def coverage(blocks):
    total = {k: sum(row[k] for row in blocks)
             for k in ("primes", "crossing", "complete", "unavailable", "outside", "eligible")}
    assert total["complete"] == sum(total[k] for k in ("eligible", "unavailable", "outside"))
    total["coverage"] = total["eligible"]/total["complete"] if total["complete"] else None
    return total


def tail_rows(gaps, cells, absolute):
    for g in sorted(set(gaps) | set(range(2, 39, 2))):
        kept = int(cells[g].sum()) if g < 41 else 0
        row = dict(g=g, complete=gaps[g], eligible=kept, omitted=gaps[g]-kept,
                   omitted_fraction=1-kept/gaps[g] if gaps[g] else None)
        for m, law in absolute.items():
            if g <= 38:
                tail = ONE - sum((p for (i, _), p in law.items() if i == g), ZERO)
                assert 0 <= tail.lo <= tail.hi <= SCALE
                row[m+"_tail_lo"], row[m+"_tail_hi"] = tail.text(16)
            else:
                row[m+"_tail_lo"] = row[m+"_tail_hi"] = None
        yield row
