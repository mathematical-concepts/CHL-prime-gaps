"""D02-E01b. Use pytest with AST019_RESEARCH_ROOT for local frozen controls."""
from __future__ import annotations

import csv
import gzip
import json
import os
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import exp, fsum, inf, isclose, isfinite
from pathlib import Path
from time import perf_counter

import pytest

from chl_kernel import CHLKernel
from chl_kernel.telemetry import telemetry_start, write_telemetry
from supplemental_audits.ast019.comparison import (
    CHL, CUTOFFS, GAPS, LOG_X, compare, grid, kl,
)
from supplemental_audits.ast019.hybrid import hybrid_cell, hybrid_metrics, retention
from supplemental_audits.ast019.oracles import LocalSieve, Wheel


def frozen_controls(root: Path, y: int) -> dict:
    run = "v2_release_chl2_main" if y == 47 else "v2_release_chl2_y_sweep/Y31"
    folder = root / "outputs" / run
    config = json.loads((folder / "chl2_config.json").read_text("utf8"))
    assert config["Y"] == y and config["path_exclusion_enabled"]
    assert config["log_x"] == LOG_X
    metrics = folder / "chl2_metrics_by_block.csv"
    digest = {
        31: "eed05e02ebbd7b98f03f445a9107f87237c03a168fd2e1418ef32ed3b60b88f9",
        47: "56d3f2a32ed0308fdb22a08f9d040b27ca6736fd4633da9f02bd26db3dd0a3c1",
    }
    assert sha256(metrics.read_bytes()).hexdigest() == digest[y]
    names = {"CHL1_ratio_only_cond_eta": "CHL1", "CHL2_path_excl_cond_eta": "CHL2"}
    slopes = {}
    with metrics.open(encoding="utf-8-sig", newline="") as stream:
        for record in csv.DictReader(stream):
            if record["filter_name"] == "ALL" and record["model"] in names:
                key = names[record["model"]], int(record["block"])
                assert key not in slopes
                slopes[key] = float(record["eta"])
    assert set(slopes) == {(m, b) for m in CHL for b in range(1, 11)}
    assert all(map(isfinite, slopes.values()))
    return slopes


def coverage(root: Path, exact: dict) -> dict:
    """Read aggregate counts only. No empirical score or fit."""
    total = in_grid = positive = rows = grid_rows = 0
    union = set()
    for block in range(1, 11):
        path = root / "data/ds1_1e11_w2e9_g2400/blocks" / f"parent_wide_B{block:02}.csv.gz"
        with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                g, h, count = (int(row[k]) for k in ("g1", "g2", "H"))
                if count <= 0:
                    continue
                total += count
                rows += 1
                union.add((g, h))
                if (g, h) in exact:
                    grid_rows += 1
                    in_grid += count
                    if exact[g, h]["C_gh"]:
                        positive += count
    assert total == 78_934_825
    return dict(total=total, in_grid=in_grid, positive=positive, block_pairs=rows,
                grid_block_pairs=grid_rows, unique=len(union), grid_unique=len(union & exact.keys()))


def check_exact(y, cells):
    sieve = LocalSieve(y)
    chl = CHLKernel(Y=y, log_x=LOG_X)
    assert len(cells) == len(GAPS)**2
    for g in GAPS:
        marginal = cells[g, GAPS[0]]["C_g"]
        if marginal:
            inside = sum(cells[g, h]["K"] for h in GAPS)
            assert 0 < inside <= 1
            if y <= 7:
                assert inside == 1
        for h in GAPS:
            c, reverse = cells[g, h], cells[h, g]
            assert c["C_gh"] == reverse["C_gh"]
            assert 0 <= c["C_gh"] <= marginal
            if not marginal:
                assert c["K"] is None
            else:
                units = sieve.theta * sieve.period
                assert marginal / units * c["K"] == reverse["C_gh"] / units
                if reverse["C_g"]:
                    assert marginal * c["K"] == reverse["C_g"] * reverse["K"]
            if not c["V3"]:
                assert c["P_BFT"] is None and c["mu_future"] is None
                assert chl.log_R(g, h) == -inf
                continue
            assert exp(chl.log_R(g, h)) == pytest.approx(float(c["R"]), rel=1e-13, abs=0)
            assert chl.omega_path(g, h) == pytest.approx(c["omega"], abs=1e-13, rel=0)
            assert c["future"] == 1-c["mu_future"]+c["T2"]+c["order_ge3"]
            if not marginal:
                continue
            assert c["K"] == sieve.theta * c["R"] * c["P_BFT"]
            if c["conditional_future"] is None:
                assert c["F_history"] == c["P_BFT"] == 0
            else:
                assert c["P_BFT"] == c["F_history"] * c["conditional_future"]
            if c["P_BFT"]:
                parts = ("scale", "exponential", "dependence", "history_future", "history_update")
                assert isclose(fsum(c[k] for k in parts), c["log_correction"], abs_tol=2e-14)
            else:
                assert "log_correction" not in c


def check_metrics(rows, pairs, cells):
    def group(record):
        return tuple(record[k] for k in ("Y", "support", "model", "block", "g"))

    groups = defaultdict(list)
    for pair in pairs:
        groups[group(pair)].append(pair)
    assert len(rows) == len(groups)
    for row in rows:
        entries = groups[group(row)]
        assert isclose(fsum(e["p"] for e in entries), 1, abs_tol=1e-14, rel_tol=0)
        assert isclose(fsum(e["ref_p"] for e in entries), 1, abs_tol=1e-14, rel_tol=0)
        assert 0 <= row["tv"] <= 1 and row["tv"] + 1e-14 >= row["unsupported_mass"]
        assert -1e-14 <= row["kl_exact_model"] < inf
        assert (row["kl_model_exact"] == inf) == (row["unsupported_mass"] > 0)
        if row["support"] == "positive":
            assert row["unsupported_mass"] == 0
        for e in entries:
            c = cells[row["g"], e["h"]]
            assert e["ref_p"] == float(c["K"] / (1 - row["outside"]))
            if row["model"] in CHL:
                penalty = c["P_CHL2"] if row["model"] == "CHL2" else 1
                weight = float(c["R"]) * penalty * exp(row["eta"] * e["h"])
                assert isclose(e["raw"], weight, rel_tol=1e-13)
            if e["ref_p"]:
                assert isclose(e["raw_log_ratio"] + row["log_normalization"],
                               e["p_log_ratio"], abs_tol=2e-14)
            else:
                assert e["p_relative_abs"] is None and e["p_log_ratio"] is None


def write_csv(path, records):
    fields = dict.fromkeys(k for row in records for k in row)
    with path.open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(fields))
        writer.writeheader()
        writer.writerows(records)


def test_progressive_sweep():
    telemetry = telemetry_start()
    root = os.getenv("AST019_RESEARCH_ROOT")
    samples, summaries, details, timings = [], [], [], []
    for y in CUTOFFS:
        start = perf_counter()
        cells = grid(y)
        check_exact(y, cells)
        slopes = frozen_controls(Path(root), y) if root and y in (31, 47) else {}
        rows, pairs = compare(y, cells, slopes)
        check_metrics(rows, pairs, cells)
        samples.extend({"Y": y, **c} for c in cells.values())
        summaries.extend(rows)
        details.extend(pairs)
        timings.append({
            "Y": y, "seconds": perf_counter()-start, "exact_cells": len(cells),
            "positive": sum(bool(c["K"]) for c in cells.values()),
            "undefined": sum(c["K"] is None for c in cells.values()),
        })
    scope = coverage(Path(root), cells) if root else None
    if os.getenv("AST019_EXPORT") == "1":
        out = Path("outputs/ast019") / ("frozen" if root else "neutral")
        out.mkdir(exist_ok=True, parents=True)
        write_csv(out / "factors.csv", samples)
        write_csv(out / "rows.csv", summaries)
        write_csv(out / "pairs.csv", details)
        write_telemetry(out / "telemetry.json", telemetry, sweep=timings, coverage=scope,
                        rows=len(summaries), comparisons=len(details))
    print("Fixed sieve:", len(samples), "cells,", len(summaries), "rows,", len(details), "comparisons")
    print("Coverage:", scope)


def test_reversibility_does_not_imply_markov():
    a = Wheel(5)
    assert a.kernel(6, 2) == Fraction(1, 2)
    assert a.kernel(2, 6) == Fraction(1, 3)
    assert a.kernel(4, 2) == Fraction(2, 3)
    cycle = a.gaps + a.gaps[:2]
    after = [z for x, y, z in zip(cycle, cycle[1:], cycle[2:]) if (x, y) == (6, 4)]
    assert after == [2]
    assert kl({2: 1, 4: 0}, {2: 0, 4: 1}) == inf


def planning_coverage(root: Path) -> dict:
    """Aggregate prospective span masks only. Never score or run a larger grid."""
    totals = {s: 0 for s in (24, 32, 40, 48, 64)}
    n = 0
    for block in range(1, 11):
        path = root / "data/ds1_1e11_w2e9_g2400/blocks" / f"parent_wide_B{block:02}.csv.gz"
        with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as stream:
            for row in csv.DictReader(stream):
                count = int(row["H"])
                span = int(row["g1"]) + int(row["g2"])
                n += count
                for s in totals:
                    if span <= s:
                        totals[s] += count
    assert n == 78_934_825
    return {"total": n, "span_at_most": totals}


def check_hybrid(y, cells):
    kernel = CHLKernel(Y=y, log_x=LOG_X)
    masses = {g: sum(cells[g, h]["J3"] for h in GAPS) for g in GAPS}
    for g in GAPS:
        mass = sum(cells[g, h]["K"] for h in GAPS)
        assert 0 < mass < 1
        for h in GAPS:
            cell = cells[g, h]
            reverse = cells[h, g]
            rho = cell["c"] * cell["theta"]
            assert isclose(float(rho), 1/LOG_X, rel_tol=1e-15)
            assert cell["J2"] == cells[g, 2]["J2"] > 0
            assert cell["J3"] == reverse["J3"]
            assert cell["J2"] / rho * cell["K"] == reverse["J2"] / rho * reverse["K"]
            reverse_mass = masses[h] / reverse["J2"]
            assert masses[g] * cell["K"] / mass == masses[h] * reverse["K"] / reverse_mass
            assert bool(cell["K"]) == bool(cell["V3"])
            if not cell["V3"]:
                assert cell["K"] == 0 and not cell["K_fixed"]
                continue
            assert cell["mu"] == cell["single_sum"]
            assert isclose(float(cell["mu"]), kernel.omega_path(g, h), abs_tol=1e-13, rel_tol=0)
            assert cell["K"] == rho * cell["R"] * cell["P_c"]
            assert cell["P_c"] == cell["F_history"] * cell["conditional_future"]
            assert all(0 < cell[k] <= 1 for k in ("Q2", "Q3", "independent", "future",
                                                  "conditional_future"))
            terms = ("exponential", "dependence", "history_future", "history_update")
            assert isclose(fsum(cell[k] for k in terms), cell["log_correction"], abs_tol=2e-14)
            if y == 2:
                assert cell["K"] == cell["c"] * (1-cell["c"])**(h//2-1)


def check_hybrid_metrics(rows, pairs, cells):
    def group(record):
        return tuple(record[k] for k in ("Y", "mode", "model", "block", "g"))

    groups = defaultdict(list)
    for p in pairs:
        groups[group(p)].append(p)
    assert len(groups) == len(rows)
    neutral = {group(p) + (p["h"],): p["p"] for p in pairs if p["mode"] == "neutral"}
    for row in rows:
        entries = groups[group(row)]
        assert isclose(fsum(p["p"] for p in entries), 1, abs_tol=1e-14, rel_tol=0)
        assert isclose(fsum(p["ref_p"] for p in entries), 1, abs_tol=1e-14, rel_tol=0)
        assert (row["kl_exact_model"] == inf) == any(p["p"] == 0 for p in entries)
        assert row["kl_model_exact"] < inf
        assert 0 <= row["tv"] <= 1
        assert any(p["h"] == p["anchor"] and p["odds_error"] == 0 for p in entries)
        for p in entries:
            c = cells[p["g"], p["h"]]
            assert p["ref_p"] == float(c["K"] / (1 - row["outside"]))
            if p["model"] == "fixed":
                mass = sum(cells[p["g"], h]["K_fixed"] for h in GAPS)
                assert isclose(p["p"], float(c["K_fixed"] / mass), rel_tol=1e-13)
            elif p["model"] == "poisson":
                key = (p["Y"], "neutral", "CHL2", 0, p["g"], p["h"])
                assert isclose(p["p"], neutral[key], rel_tol=1e-13)
            elif p["model"] in CHL:
                weight = float(c["R"]) * exp(row["eta"] * p["h"])
                if p["model"] == "CHL2":
                    weight *= c["poisson"]
                assert isclose(p["raw"], weight, rel_tol=1e-13)


def test_hybrid_sweep():
    telemetry = telemetry_start()
    root = os.getenv("AST019_RESEARCH_ROOT")
    samples, summaries, details, timings = [], [], [], []
    for y in CUTOFFS:
        start = perf_counter()
        sieve = LocalSieve(y)
        c = retention(sieve)
        cells = {(g, h): hybrid_cell(sieve, g, h, c) for g in GAPS for h in GAPS}
        check_hybrid(y, cells)
        slopes = frozen_controls(Path(root), y) if root and y in (31, 47) else {}
        rows, pairs = hybrid_metrics(y, cells, slopes)
        check_hybrid_metrics(rows, pairs, cells)
        for row in rows:
            fixed = [cells[row["g"], h]["K_fixed"] for h in GAPS]
            row["outside_fixed"] = 1 - sum(fixed) if fixed[0] is not None else None
        samples.extend({"Y": y, **cell} for cell in cells.values())
        summaries.extend(rows)
        details.extend(pairs)
        timings.append({
            "Y": y, "seconds": perf_counter()-start, "c": float(c),
            "positive": sum(bool(cell["K"]) for cell in cells.values()),
            "fixed_positive": sum(bool(cell["K_fixed"]) for cell in cells.values()),
        })
    scope = planning_coverage(Path(root)) if root else None
    if os.getenv("AST019_EXPORT") == "1":
        out = Path("outputs/ast019/hybrid") / ("frozen" if root else "neutral")
        out.mkdir(exist_ok=True, parents=True)
        for name, records in (("factors", samples), ("rows", summaries), ("pairs", details)):
            write_csv(out / f"{name}.csv", [
                {k: float(v) if isinstance(v, Fraction) else v for k, v in rec.items()}
                for rec in records
            ])
        write_telemetry(out / "telemetry.json", telemetry, sweep=timings, coverage=scope,
                        rows=len(summaries), comparisons=len(details))
    print("Hybrid:", len(samples), "cells,", len(summaries), "rows,", len(details), "comparisons")


def test_e01_limits_and_enclosures():
    from supplemental_audits.ast019.intervals import Box, ONE, ZERO, log_height
    from supplemental_audits.ast019.pilot import EARLY, SQUARE, TRIANGLE
    from supplemental_audits.ast019.pilot_budget import Budget, MAX_LOCAL, MAX_STATES, StopPilot

    assert len(TRIANGLE) == len(set(TRIANGLE)) == 120
    assert len(SQUARE) == 36 and len(EARLY) == 7
    assert all(g+h <= 32 and g % 2 == h % 2 == 0 for g, h in TRIANGLE)
    assert log_height().overlaps(Box.ratio(10**11).log())
    assert (-Box.ratio(2, 3) / Box.ratio(7, 5)).contains(Fraction(-10, 21))
    assert abs(Box(-2, 5)) == Box(0, 5)
    assert Box.ratio(3, 5).log().exp().contains(Fraction(3, 5))
    with pytest.raises(ValueError):
        ONE / ZERO
    budget = Budget()
    budget.local = MAX_LOCAL
    with pytest.raises(StopPilot):
        budget.charge("guard")
    with pytest.raises(StopPilot):
        budget.active(MAX_STATES)


def test_e01b_split_and_transition_limit():
    from supplemental_audits.ast019.pilot import CAP_THREE, EXPANDED, RING, TRIANGLE
    from supplemental_audits.ast019.pilot_budget import Budget, MAX_TRANSITIONS, StopPilot

    assert len(set(EXPANDED)) == len(EXPANDED) == 190
    assert all(g+h <= 40 and min(g, h) > 0 and not (g % 2 or h % 2) for g, h in EXPANDED)
    assert set(EXPANDED) - set(TRIANGLE) == set(RING)
    assert len(RING) == 70
    assert {k for k in RING if k not in CAP_THREE} == {k for k in RING if min(k) <= 4}
    budget = Budget()
    budget.transitions = MAX_TRANSITIONS - 1
    budget.transition()
    with pytest.raises(StopPilot):
        budget.transition()
    assert budget.transitions == MAX_TRANSITIONS


@pytest.mark.skipif(os.getenv("AST019_E01") not in ("1", "b"), reason="Dedicated E01 or E01b process")
def test_e01_pilot():
    from supplemental_audits.ast019.pilot import (
        CAP_THREE, EARLY, EXPANDED, TRIANGLE, certify_grid, histogram_records, verify_first_moments,
    )
    from supplemental_audits.ast019.pilot_budget import Budget
    from supplemental_audits.ast019.pilot_metrics import (
        EXTENDED_LISTS, ORIGINAL_LISTS, certificate_appendix, comparison, factor_record,
        projections, public_kernel, record, regress_square, verify_support_changes,
    )

    expanded = os.getenv("AST019_E01") == "b"
    label = "E01b" if expanded else "E01"
    support = EXPANDED if expanded else TRIANGLE
    histories = {} if expanded else None
    focus = "expanded" if expanded else "triangle"
    out = Path("outputs/ast019") / label.lower() / ("frozen" if os.getenv("AST019_RESEARCH_ROOT") else "neutral")
    out.mkdir(exist_ok=True, parents=True)
    cells, rows, pairs = {}, [], []
    budget = Budget()
    phase = "limits"
    telemetry = telemetry_start()
    snapshots = {}
    try:
        budget.restrict_process()
        phase = "grid"
        c = certify_grid(budget, cells, histories=histories)
        assert tuple(cells) == support
        assert {k for k, v in cells.items() if not v["closed"]} <= (CAP_THREE if expanded else EARLY)
        assert any(not v["closed"] for v in cells.values())
        snapshots[phase] = budget.snapshot()
        if expanded:
            phase = "moments"
            verify_first_moments(budget, cells, c, public_kernel(budget))
            snapshots[phase] = budget.snapshot()
        phase = "D08"
        regress_square(budget, cells)
        snapshots[phase] = budget.snapshot()
        phase = "comparisons"
        root = os.getenv("AST019_RESEARCH_ROOT")
        slopes = frozen_controls(Path(root), 47) if root else {}
        comparison(budget, cells, slopes, rows, pairs,
                   supports=EXTENDED_LISTS if expanded else ORIGINAL_LISTS)
        snapshots[phase] = budget.snapshot()
        if expanded:
            phase = "E01"
            subset = {k: cells[k] for k in TRIANGLE}
            old = "\n".join(certificate_appendix(subset, rows, pairs)) + "\n"
            assert old == Path("docs/AST_019_E01_CERTIFICATES.md").read_text(encoding="utf8")
            snapshots[phase] = budget.snapshot()
            phase = "invariance"
            changes = [record(x) for x in verify_support_changes(budget, rows, pairs)]
            assert changes and all(x["unresolved"] == 0 for x in rows)
            assert {x["g"] for x in rows if not x["admitted"]} == {38}
            snapshots[phase] = budget.snapshot()
        phase = "export"
        if expanded:
            write_csv(out / "changes.csv", changes)
            hist = list(histogram_records(histories, cells))
            assert len(hist) == 209
            (out / "histograms.json").write_text(
                json.dumps(dict(Y=47, events=hist), indent=2) + "\n", encoding="utf8")
        appendix = "\n".join(certificate_appendix(cells, rows, pairs, expanded=expanded)) + "\n"
        (out / f"AST_019_{label}_CERTIFICATES.md").write_text(appendix, encoding="utf8")
        budget.check()
        for name, records in (("factors", [factor_record(v) for v in cells.values()]),
                              ("projections", [record(v) for v in projections(cells, pairs, focus)]),
                              ("rows", [record(v) for v in rows]),
                              ("pairs", [record(v) for v in pairs])):
            budget.check()
            write_csv(out / f"{name}.csv", records)
        budget.check()
        snapshots[phase] = budget.snapshot()
        phase = "complete"
    finally:
        pending = [k for k in support if k not in cells]
        write_telemetry(out / "telemetry.json", telemetry, stage=phase,
                        pending_grid=pending, resources=budget.snapshot(), snapshots=snapshots,
                        rows=len(rows), comparisons=len(pairs), cells=len(cells))
    print(label, c.text(24), budget.snapshot())
