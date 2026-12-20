"""Opt-in E02 phases via pytest. Never generate or fit during ordinary tests."""
from __future__ import annotations

import csv
import json
import math
import os
import platform
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from data_generation.generate_prime_gap_blocks import segmented_sieve_to_file, simple_sieve
from paper_audits.chl2_consecutive_exclusion_audit import stream_prime_values
from supplemental_audits.ast019 import pilot_budget
from supplemental_audits.ast019.intervals import Box, SCALE, ZERO, log_height
from supplemental_audits.ast019.pilot import EXPANDED
from supplemental_audits.ast019.scoring import (
    DESIGNS, REPS, bootstrap, coverage, inference, losses, paired, percentile, tail_rows,
)
from supplemental_audits.ast019.validation import (
    CERT, CHL, CHUNK, HIST_SHA, MODELS, TRAIN_SHA, census, digest, fingerprint,
    fit, law_hash, locked_models, reference,
)

DRAW = "f74b210ee27db5256ece38e39ba00a8ae25c9e6c"
FREEZE = "b9665541be5b041ad174cd3131a7eb7fb9a4fcc0"
E01B = "2944c096a8bbff84f3779886afadedd6f2d3bba8"
L, U = 114_000_000_000, 114_500_000_000
OUT = Path("outputs/ast019/e02")
LOCK = Path("docs/ast019_e02/lock.json")
DATA = Path("data/ds1_1e11_w2e9_g2400/real_primes.csv.gz")
LIMITS = dict(cpu=1, workers=1, wall=3600, memory=4 << 30, disk=8 << 30,
              chunk=CHUNK, segment=10_000_000)


def utc():
    return datetime.now(timezone.utc).isoformat()


def save(path, obj):
    with path.open("x", encoding="utf8", newline="\n") as f:
        json.dump(obj, f, indent=2, allow_nan=False)
        f.write("\n")


def table(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def git(*args):
    return subprocess.check_output(["git", *args], encoding="utf8").strip()


def preflight(implementation, verification=None):
    assert git("rev-parse", DRAW+"^") == FREEZE
    assert git("rev-parse", implementation+"^") == DRAW
    docs = dict(E02_WINDOWS="e8b3b6911fc7dc4b292ec52df218836244d34f8e",
                E02_PROTOCOL="022a4dad4943888e1ce64c8b58a9358e03c9188b",
                E02_PROVENANCE="6479f50e3624589303eb477a48ade3b8559b2e4c",
                E01b_CERTIFICATES="62b88cf9d5c3a43ad1ad73ed75602b9c03b6da05",
                E02_DRAW="8826bb6938c94ac104b1fab0597d06a0ea09335e")
    files = {"docs/AST_019_"+k+".md": v for k, v in docs.items()}
    files["docs/AST_019_E02_DRAW.jsonl"] = "edb91516baef6d6677579739b177c30e9fb151cf"
    for path, blob in files.items():
        assert git("rev-parse", DRAW+":"+path) == git("hash-object", path) == blob
    original = ["chl_kernel", "data_generation", "paper_audits",
                *["supplemental_audits/ast019/"+n+".py" for n in
                  ("intervals", "pilot", "pilot_budget", "oracles")]]
    git("diff", "--exit-code", E01B, "--", *original)
    git("diff", "--exit-code", verification or implementation, "--", "tests", "supplemental_audits")
    paths = git("ls-files", "--", "chl_kernel", "supplemental_audits/ast019",
                "tests/test_ast019_e02.py", "data_generation/generate_prime_gap_blocks.py",
                "paper_audits/chl2_consecutive_exclusion_audit.py").splitlines()
    text = Path("docs/AST_019_E02_DRAW.md").read_text("utf8")
    blocks = [tuple(map(int, row)) for row in
              re.findall(r"^\| (\d+) \| (\d+) \| (\d+) \|$", text, re.M)]
    assert blocks == [(j, L+j*10**7, L+(j+1)*10**7) for j in range(50)]
    assert blocks[-1][2] == U
    return dict(implementation=implementation, draw=DRAW, freeze=FREEZE, e01b=E01B,
                blobs=files, certificate_sha256=digest(CERT), histogram_sha256=HIST_SHA,
                code_sha256={p: digest(Path(p)) for p in paths},
                environment=dict(python=sys.version, system=platform.platform(),
                                 numpy=np.__version__, pandas=pd.__version__, pytest=pytest.__version__),
                mask_source=str(CERT), Y=47, x=10**11, log_x=list(log_height().text(24)),
                window="W19", L=L, U=U, partition="AST_019_E02_DRAW.md section 4",
                training=DATA.as_posix(), training_sha256=TRAIN_SHA,
                training_edges=train_edges().tolist(), tick_scale=SCALE,
                limits=LIMITS, designs=[list(pair) for pair in DESIGNS], replicates=REPS,
                contrasts=["CHL2-CHL1", "CHL2-hybrid"], conditioning="within block and mask",
                authority="AST-019 — AUTORIZACIÓN DEFINITIVA DE E02",
                provenance="Prospective. Undocumented prior exposure remains possible.")


def train_edges():
    edges = np.arange(11, dtype=np.int64)*200_000_000 + 100_000_000_000
    edges[-1] += 1
    return edges


class Resources:
    def __init__(self, monkeypatch, start=None):
        self.started = time.time() if start is None else start
        monkeypatch.setattr(pilot_budget, "MEMORY", LIMITS["memory"])
        monkeypatch.setattr(pilot_budget, "SECONDS", LIMITS["wall"])
        self.budget = pilot_budget.Budget()
        self.budget.restrict_process()
        for lib in ("OMP", "OPENBLAS", "MKL", "NUMEXPR"):
            assert os.environ[lib+"_NUM_THREADS"] == "1"
        assert not os.getenv("PYTEST_XDIST_WORKER")
        self.stages = {}
        self.check()

    def check(self):
        self.budget.check()
        assert 0 <= time.time()-self.started < LIMITS["wall"]
        disk = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
        # Reserve at least one worst-case segment plus metadata before writes.
        assert disk + (128 << 20) < LIMITS["disk"]
        return disk

    def record(self, name):
        disk = self.check()
        snap = self.budget.snapshot()
        self.stages[name] = dict(utc=utc(), cumulative_wall=time.time()-self.started,
                                 local_wall=snap["wall"], local_cpu=snap["cpu"],
                                 cores=snap["cores"], peak_bytes=snap["peak_bytes"], disk=disk)
        print(name, self.stages[name], flush=True)


def train(folder, resources):
    source = Path(os.environ["AST019_RESEARCH_ROOT"])/DATA
    inputs = preflight(git("rev-parse", "HEAD"))
    assert digest(source) == TRAIN_SHA
    with source.with_name("ds1_manifest_sha256.csv").open(encoding="utf-8-sig") as f:
        record, = (r for r in csv.DictReader(f) if r["path"] == source.name)
        assert record["sha256"] == TRAIN_SHA and int(record["bytes"]) == source.stat().st_size
    ref = reference()
    mask, logs, absolute, neutral = ref
    inputs.update(mask=mask, mask_sha256=fingerprint(mask), absolute_sha256=law_hash(absolute),
                  neutral_sha256=law_hash(neutral))
    save(folder/"inputs.json", inputs)
    resources.record("A")
    blocks, cells, _ = census(stream_prime_values(source, CHUNK), train_edges(), mask,
                              resources.check)
    pooled = cells.sum(axis=0)
    fits = {m: fit(m, logs[m], mask, pooled) for m in CHL}
    models = locked_models(ref, fits)
    save(folder/"parameters.json", fits)
    table(folder/"counts.csv", [dict(g=g, h=h, count=int(pooled[g, h])) for g, h in logs["CHL1"]])
    resources.record("B")
    lock = dict(inputs=inputs, started=resources.started, training=coverage(blocks),
                blocks=blocks, fits=fits, fits_sha256={m: fingerprint(v) for m, v in fits.items()},
                probabilities_sha256=law_hash(models), resources=resources.stages,
                files={p.name: digest(p) for p in sorted(folder.iterdir())})
    save(folder/"lock.json", lock)
    print("LOCK", digest(folder/"lock.json"), fits, flush=True)


def read_lock():
    revision = git("rev-parse", "HEAD")
    assert git("rev-parse", revision+":"+LOCK.as_posix()) == git("hash-object", LOCK.as_posix())
    assert digest(LOCK) == digest(OUT/"training/lock.json")
    lock = json.loads(LOCK.read_text("utf8"))
    for name, value in lock["files"].items():
        assert digest(OUT/"training"/name) == value
    inputs = lock["inputs"]
    # The pre-exposure serialization repair is pinned separately from the DS1 lock.
    repair = LOCK.with_name("preflight.json")
    assert git("rev-parse", revision+":"+repair.as_posix()) == git("hash-object", repair.as_posix())
    amendment = json.loads(repair.read_text("utf8"))
    assert git("rev-parse", "HEAD^") == amendment["lock_commit"]
    assert digest(LOCK) == amendment["lock_sha256"]
    assert git("rev-parse", "HEAD^^") == inputs["implementation"]
    test = "tests/test_ast019_e02.py"
    assert git("diff", "--name-only", inputs["implementation"], revision,
               "--", "tests", "supplemental_audits") == test
    current = preflight(inputs["implementation"], revision)
    expected = dict(inputs["code_sha256"])
    assert expected[test] == amendment["before_sha256"]
    expected[test] = amendment["after_sha256"]
    assert current.pop("code_sha256") == expected
    for k, v in current.items():
        assert inputs[k] == v, k
    ref = reference()
    frozen_mask = {int(k): v for k, v in inputs["mask"].items()}
    assert fingerprint(ref[0]) == inputs["mask_sha256"] == fingerprint(frozen_mask)
    assert law_hash(ref[2]) == inputs["absolute_sha256"]
    assert law_hash(ref[3]) == inputs["neutral_sha256"]
    for m in CHL:
        assert fingerprint(lock["fits"][m]) == lock["fits_sha256"][m]
    models = locked_models(ref, lock["fits"])
    assert law_hash(models) == lock["probabilities_sha256"]
    return revision, ref, models


def segments(folder, resources):
    base = simple_sieve(math.isqrt(U-1))
    records = []
    for b in range(50):
        resources.check()
        low = L+b*10**7
        high = low+10**7-1
        path = folder/f"W19_{b:02}.npy"
        assert not path.exists()
        meta = segmented_sieve_to_file((b, low, high, str(path), base))
        assert (meta["idx"], meta["low"], meta["high"], meta["path"]) == (b, low, high, str(path))
        assert 0 < meta["count"] <= CHUNK
        records.append(dict(b=b, low=low, high=high, count=meta["count"], sha256=digest(path)))
    table(folder/"segments.csv", records)
    for row in records:
        resources.check()
        path = folder/f"W19_{row['b']:02}.npy"
        assert digest(path) == row["sha256"]
        p = np.load(path, allow_pickle=False)
        assert p.dtype == np.uint64 and p.shape == (row["count"],)
        assert row["low"] <= int(p[0]) and int(p[-1]) <= row["high"]
        row.update(first=int(p[0]), last=int(p[-1]))
        yield p
    table(folder/"integrity.csv", records)


def evaluate(folder, resources):
    revision, ref, models = read_lock()
    resources.record("verify_lock")
    save(folder/"consumed.json", dict(window="W19", consumed_utc=utc(), verification=revision,
                                      lock=git("rev-parse", "HEAD^"),
                                      reusable_for_informed_changes=False))
    edges = np.arange(51, dtype=np.int64)*10**7 + L
    blocks, cells, gaps = census(segments(folder, resources), edges, ref[0], resources.check)
    total = coverage(blocks)
    pooled = cells.sum(axis=0)
    assert total["eligible"] == int(pooled.sum())
    with (folder/"integrity.csv").open() as f:
        for record, block in zip(csv.DictReader(f), blocks, strict=True):
            assert int(record["b"]) == block["b"] and int(record["count"]) == block["primes"]
    table(folder/"tails.csv", list(tail_rows(gaps, pooled, ref[2])))
    table(folder/"pairs.csv", [dict(g=g, h=h, admitted=int(h in ref[0].get(g, [])),
                                    count=int(pooled[g, h])) for g, h in EXPANDED])
    np.save(folder/"counts.npy", cells)
    save(folder/"coverage.json", total)
    resources.record("C")
    groups = []
    for block, frame in zip(blocks, cells, strict=True):
        resources.check()
        scores, sums = losses(models, frame)
        groups.append((block["eligible"], *sums))
        for m in MODELS:
            for field in ("nats", "error_h"):
                block[m+"_"+field] = (sum(map(float, scores[m][field]))/2 if scores else None)
        for j, diff in enumerate(sums, 1):
            block[f"D{j}_lo"], block[f"D{j}_hi"] = diff.text(16)
            block[f"P{j}"] = diff.mid/block["eligible"] if scores else None
    table(folder/"blocks.csv", blocks)
    scores, sums = losses(models, pooled)
    for j in (1, 2):
        assert sum((group[j] for group in groups), ZERO) == sums[j-1]
    save(folder/"scores.json", scores)
    resources.record("D")
    result = inference(groups, resources.check)
    save(folder/"uncertainty.json", result)
    resources.record("E")
    save(folder/"manifest.json", dict(lock_commit=git("rev-parse", "HEAD^"),
         verification_commit=revision, lock_sha256=digest(LOCK),
         resources=resources.stages, pending=[], consumed=True,
         files={p.name: digest(p) for p in sorted(folder.iterdir())}))
    resources.record("complete")
    print(total, result, flush=True)


@pytest.mark.skipif(os.getenv("AST019_E02") not in ("training", "evaluation"),
                    reason="Dedicated E02 process only")
def test_e02_phase(monkeypatch):
    if not __debug__:
        raise RuntimeError("Integrity assertions require standard Python execution")
    stage = os.environ["AST019_E02"]
    start = None if stage == "training" else json.loads(LOCK.read_text("utf8"))["started"]
    resources = Resources(monkeypatch, start)
    if stage == "training":
        assert not OUT.exists() and not LOCK.exists()
    folder = OUT/("evaluation_w19" if stage == "evaluation" else stage)
    folder.mkdir(parents=True, exist_ok=False)
    try:
        (train if stage == "training" else evaluate)(folder, resources)
    except Exception as exc:
        save(folder/"failure.json", dict(utc=utc(), phase=stage, error=repr(exc),
                                         completed=resources.stages))
        raise


def test_e02_chunk_boundaries():
    p = np.array([101, 103, 107, 109, 113, 127, 131, 137])
    mask = {2: [4], 4: [2, 6], 14: [4]}
    for parts in ([p], np.split(p, [1, 3, 5, 6]), np.split(p, 8)):
        blocks, cells, gaps = census(parts, [100, 110, 140], mask, lambda: None)
        assert [b["crossing"] for b in blocks] == [1, 1]
        assert [b["eligible"] for b in blocks] == [2, 2]
        assert cells[0, 2, 4] == cells[0, 4, 2] == cells[1, 14, 4] == cells[1, 4, 6] == 1
        assert gaps == {2: 1, 4: 2, 14: 1}
    with pytest.raises(ValueError, match="Structural zero"):
        census([p[:3]], [100, 110], {}, lambda: None)
    with pytest.raises(AssertionError):
        census([p[:3], p[2:]], [100, 140], mask, lambda: None)
    blocks, _, _ = census([np.array([101, 139, 143, 185])], [100, 200], mask, lambda: None)
    assert blocks[0]["unavailable"] == blocks[0]["outside"] == 1


def test_e02_percentiles_and_pairing(monkeypatch):
    from supplemental_audits.ast019 import scoring
    sample = [Box.ratio(i) for i in range(-100, 100)]
    for q in (1, 79):
        assert percentile(sample, q).contains(Fraction(199*q, 80)-100)
    assert paired([(0, ZERO, ZERO)]) is None
    groups = [(i+1, Box.ratio(i), Box.ratio(-i)) for i in range(50)]
    monkeypatch.setattr(scoring, "REPS", 100)
    for length, seed in DESIGNS:
        got = bootstrap(groups, length, seed, lambda: None)
        starts = np.random.default_rng(seed).integers(50, size=(100, 50//length))
        indices = ((starts[:, :, None]+np.arange(length)) % 50).reshape(100, 50)
        expected = indices.sum(axis=1)/(indices+1).sum(axis=1)
        for label, sign in [("P1", 1), ("P2", -1)]:
            for field, q in [("lower", 0.0125), ("upper", 0.9875)]:
                assert float(got[label][field][0]) == pytest.approx(
                    np.quantile(sign*expected, q), abs=1e-14)
    empty = bootstrap([(0, ZERO, ZERO)]*50, 5, 190840, lambda: None)
    assert empty["missing"] == 100


def test_e02_synthetic_fit():
    mask = {2: [4, 6, 10]}
    base = {(2, h): ZERO for h in mask[2]}
    cells = np.zeros((41, 41), np.int64)
    cells[2, 4] = cells[2, 10] = 3
    # Conditional solver also normalizes the unobserved h=6.
    import supplemental_audits.ast019.validation as validation
    from unittest.mock import patch
    with patch.object(validation, "public_logs", return_value=np.zeros(3)):
        result = fit("CHL1", base, mask, cells)
    assert result["eta"] > 0 and result["n"] == 6
    law = {(2, 4): Box.ratio(1, 4), (2, 6): Box.ratio(1, 2), (2, 10): Box.ratio(1, 4)}
    scores, sums = losses({m: law for m in MODELS}, cells)
    assert all(v.contains(Fraction(0)) for v in sums)
    assert float(scores["CHL2"]["bits"][0]) == pytest.approx(2)
    assert float(scores["CHL1"]["error_h"][0]) == pytest.approx(-0.5)
    assert SCALE == 10**24
