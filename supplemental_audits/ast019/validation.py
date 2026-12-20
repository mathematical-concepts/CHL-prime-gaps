"""Locked E02 reference probabilities, streaming counts and DS1-only fit."""
from __future__ import annotations

import hashlib
import json
import math
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

from chl_kernel import CHLKernel
from paper_audits.chl2_consecutive_exclusion_audit import (
    conditional_log_probs, solve_eta_conditional,
)
from .intervals import Box, ONE, SCALE, ZERO
from .oracles import LocalSieve
from .pilot import EXPANDED, RHO, void

CERT = Path("docs/AST_019_E01b_CERTIFICATES.md")
HIST = Path("outputs/ast019/e01b/frozen/histograms.json")
HIST_SHA = "35f5e288b9af6cc5248ec5355ad587a92534c6732e0bba2851013d404963885f"
TRAIN_SHA = "c44ed68254796ddd069abf9cf80518481a7e1834e3ab225de12d3fc4848e0cb8"
CHUNK = 1_000_000
CHL = ("CHL1", "CHL2")
MODELS = (*CHL, "hybrid", "fixed", "CHL1_zero", "CHL2_zero")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def canonical(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def fingerprint(obj):
    return hashlib.sha256(canonical(obj).encode()).hexdigest()


def normalize(weights, mask):
    result = {}
    for g, hs in mask.items():
        total = sum((weights[g, h] for h in hs), ZERO)
        for h in hs:
            result[g, h] = weights[g, h] / total
            assert result[g, h].lo > 0
        assert sum((result[g, h] for h in hs), ZERO).contains(Fraction(1))
    return result


def compare_annex(mask, absolute, neutral):
    """Check all six pair columns and both absolute tails against E01b."""
    seen, rows = [], []
    for line in CERT.read_text("utf8").splitlines():
        if line.startswith("## ") and rows:
            break
        if not line.startswith("| ") or not line[2].isdigit():
            continue
        fields = [s.strip() for s in line.strip("|").split("|")]
        g = int(fields[0])
        if len(fields) == 9:
            h = int(fields[1])
            seen.append((g, h))
            assert (fields[-1] != "Z") == (h in mask.get(g, []))
            expected = [w.get((g, h), ZERO) for w in (*absolute.values(), *neutral.values())]
            values = fields[2:8]
        else:
            rows.append(g)
            tails = [ONE - sum((w[g, h] for h in mask.get(g, [])), ZERO)
                     for w in absolute.values()]
            expected = [ONE - tails[0], *tails]
            values = fields[4:7]
            assert int(fields[2]) == len(mask.get(g, []))
        for x, val in zip(expected, values, strict=True):
            if val == "-":
                assert g == 38 and x == ZERO
            else:
                assert abs(x - Box.fraction(Fraction(val))).hi <= SCALE // 10**10
    assert tuple(seen) == EXPANDED and rows == list(range(2, 39, 2))


def reference():
    assert digest(HIST) == HIST_SHA
    source = json.loads(HIST.read_text("utf8"))
    assert source["Y"] == 47 and len(source["events"]) == 209
    hist = {(e["g"], e["h"]): {int(k): n for k, n in e["counts"].items()}
            for e in source["events"]}
    sieve = LocalSieve(47)
    c = RHO / Box.fraction(sieve.theta)
    kernel = CHLKernel(Y=47, log_x=math.log(10**11))
    mask, logs = {}, {m: {} for m in CHL}
    absolute = {"hybrid": {}, "fixed": {}}
    for g, h in EXPANDED:
        past, joint = hist[g, None], hist[g, h]
        triple = (0, g, g+h)
        n = sieve.count(triple)
        assert sum(past.values()) == sieve.count((0, g))
        assert joint == hist[h, g] and sum(joint.values()) == n
        if not n:
            assert kernel.log_R(g, h) == -math.inf
            continue
        mask.setdefault(g, []).append(h)
        absolute["hybrid"][g, h] = c * void(joint, c) / void(past, c)
        absolute["fixed"][g, h] = Box.ratio(joint[0], past[0])
        ratio = Box.fraction(Fraction(n, sum(past.values())) / sieve.theta)
        singles = sum(sieve.count((*triple, g+i)) for i in range(2, h, 2))
        omega = c * Box.ratio(singles, n)
        logs["CHL1"][g, h] = ratio.log()
        logs["CHL2"][g, h] = ratio.log() - omega
        assert abs(omega.mid - kernel.omega_path(g, h)) < 1e-13
    assert len(EXPANDED) == 190 and len(mask) == 18 and len(logs["CHL1"]) == 141
    assert min(map(len, mask.values())) > 1 and 38 not in mask
    neutral = {m: normalize(w, mask) for m, w in absolute.items()}
    for m in CHL:
        neutral[m+"_zero"] = tilt(logs[m], mask, ZERO)
    compare_annex(mask, absolute, neutral)
    return mask, logs, absolute, neutral


def tilt(base, mask, slope):
    return normalize({(g, h): (v + slope * Box.ratio(h)).exp()
                      for (g, h), v in base.items()}, mask)


def census(chunks, edges, mask, check):
    """Cut ownership by all three coordinates. Carry only the last two primes."""
    n = len(edges)-1
    assert np.all(np.diff(edges) > 0)
    allowed = np.zeros((41, 41), dtype=bool)
    for g, hs in mask.items():
        allowed[g, hs] = True
    block_n, cross = np.zeros(n, np.int64), np.zeros(n, np.int64)
    by_gap = [Counter() for _ in range(n)]
    cells = np.zeros((n, 41, 41), np.int64)
    carry = np.array([], dtype=np.int64)
    for chunk in chunks:
        check()
        assert 0 < len(chunk) <= CHUNK
        p = np.concatenate((carry, np.asarray(chunk, dtype=np.int64)))
        assert edges[0] <= p[0] and p[-1] < edges[-1]
        gaps = np.diff(p)
        assert np.all(gaps > 0) and not np.any(gaps % 2)
        b = np.searchsorted(edges, p, side="right") - 1
        block_n += np.bincount(b[len(carry):], minlength=n)
        inside = b[:-2] == b[2:]
        cross += np.bincount(b[1:-1][~inside], minlength=n)
        owner = b[1:-1][inside]
        g, h = gaps[:-1][inside], gaps[1:][inside]
        for j in np.unique(owner):
            values, counts = np.unique(g[owner == j], return_counts=True)
            by_gap[j].update(dict(zip(map(int, values), map(int, counts), strict=True)))
        small = g+h <= 40
        i, a, z = owner[small], g[small], h[small]
        if not np.all(allowed[a, z]):
            raise ValueError("Structural zero observed")
        cells += np.bincount((i*41+a)*41+z, minlength=cells.size).reshape(cells.shape)
        carry = p[-2:].copy()
    blocks = []
    for j in range(n):
        complete = sum(by_gap[j].values())
        assert complete == max(0, int(block_n[j])-2)
        unavailable = sum(v for g, v in by_gap[j].items() if g not in mask)
        kept = int(cells[j].sum())
        outside = complete-unavailable-kept
        assert outside >= 0
        blocks.append(dict(b=j, primes=int(block_n[j]), crossing=int(cross[j]),
                           complete=complete, unavailable=unavailable, outside=outside,
                           eligible=kept, coverage=kept/complete if complete else None))
    assert sum(x["complete"]+x["crossing"] for x in blocks) == max(0, int(block_n.sum())-2)
    return blocks, cells, sum(by_gap, Counter())


def frame_for(base, cells):
    return pd.DataFrame([(g, h, int(cells[g, h])) for g, h in base],
                        columns=["g1", "g2", "H"])


def public_logs(m, base):
    kernel = CHLKernel(Y=47, log_x=math.log(10**11))
    fn = kernel.log_weight_chl1 if m == "CHL1" else kernel.log_weight_chl2_path
    raw = np.array([fn(*k) for k in base])
    assert all(abs(v.mid-z) < 1e-13 for v, z in zip(base.values(), raw, strict=True))
    return raw


def fit(m, base, mask, cells):
    """One public solver call. Certify the root by a monotone sign change."""
    df = frame_for(base, cells)
    raw = public_logs(m, base)
    n = int(df.H.sum())
    observed = int((df.g2 * df.H).sum())
    eta, mean = solve_eta_conditional(df, raw, observed/n)
    assert math.isfinite(eta) and abs(mean-observed/n) < 1e-10
    center = Box.fraction(Fraction(float(eta)))
    pad = Box.ratio(1, 10**14)
    bracket = Box(center.lo-pad.hi, center.hi+pad.hi)
    assert bracket.hi-bracket.lo < SCALE//10**12
    counts = {g: int(cells[g].sum()) for g in mask}

    def residual(slope):
        p = tilt(base, mask, slope)
        total = sum((v * Box.ratio(h*counts[g]) for (g, h), v in p.items()), ZERO)
        return (total - Box.ratio(observed)) / Box.ratio(n)

    lo, hi = (residual(Box(t, t)) for t in (bracket.lo, bracket.hi))
    assert lo.hi < 0 < hi.lo
    assert max(abs(lo).hi, abs(hi).hi) < SCALE//10**10
    return dict(eta=float(eta), bracket_ticks=[bracket.lo, bracket.hi],
                residual_left=lo.text(22), residual_right=hi.text(22),
                residual_at_fit=residual(center).text(22), n=n, observed_sum=observed)


def locked_models(ref, fits):
    mask, logs, absolute, neutral = ref
    models = dict(neutral)
    for m, base in logs.items():
        slope = Box(*fits[m]["bracket_ticks"])
        models[m] = tilt(base, mask, slope)
        df = frame_for(base, np.zeros((41, 41)))
        raw = public_logs(m, base)
        for label, eta in ((m, fits[m]["eta"]), (m+"_zero", 0.0)):
            actual = conditional_log_probs(df, raw, eta)
            for k, z in zip(base, actual, strict=True):
                assert abs(models[label][k].log().mid - z) < 1e-12
    return models


def law_hash(weights):
    return fingerprint({m: [[g, h, p.lo, p.hi] for (g, h), p in sorted(w.items())]
                        for m, w in weights.items()})
