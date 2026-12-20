from __future__ import annotations

import json
import re
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
import subprocess
from pathlib import Path

import pytest

from docs import build_paper as paper
from docs import build_tables

REPO = Path(__file__).resolve().parents[1]
DOCS = REPO / "docs"
SOURCE = DOCS / "whitepaper.tex"


def test_whitepaper_uses_generated_assets_and_safe_release_language() -> None:
    text = SOURCE.read_text(encoding="utf-8")
    assert r"\date{Whitepaper v2.0.0\\" in text
    assert "RC4" not in text
    assert r"\texttt{docs/SUPPLEMENT.md}" in text
    assert (DOCS / "SUPPLEMENT.md").is_file()
    assert "10.5281/zenodo.20368548" in text
    for name in (
        "table_main_likelihood",
        "table_modular_orientation_lift",
        "table_hrp_factorial_effects",
        "fig_construction_chain.pdf",
        "fig_tuple_anatomy.pdf",
        "fig_orientation_lift_kl.pdf",
        "fig_hrp_model_ranking.pdf",
        "fig_repro_pipeline.pdf",
    ):
        assert name in text

    assert "absolute\\_prime\\_os\\_previous\\_gap\\_conditioned" in text
    assert "naive\\_table4\\_legacy" in text
    assert "missing upstream moduli" in text
    assert "withdrawn as a scientific baseline" in text
    assert "not identify $\\Omega_Y^{\\mathrm{path}}$ as an autonomous modular mechanism" in text
    assert "Quantitative low-wheel and local LOS" in text

    assert "fig07_negative_controls" not in text
    assert "Truncated LOS projections" not in text
    assert "The inadequacy of higher-order low-wheel clusters" not in text
    assert "reference_outputs" not in text


def test_release_metadata_and_reproduction_documents_are_v2() -> None:
    citation = (REPO / "CITATION.cff").read_text(encoding="utf-8")
    pyproject = (REPO / "pyproject.toml").read_text(encoding="utf-8")
    readme = (REPO / "README.md").read_text(encoding="utf-8")
    reproduce = (DOCS / "REPRODUCE_V2_0_0.md").read_text(encoding="utf-8")
    release_notes = (REPO / "RELEASE_NOTES_v2.0.0.md").read_text(encoding="utf-8")

    assert 'version: "2.0.0"' in citation
    assert "10.5281/zenodo.20368548" in citation
    assert 'version = "2.0.0"' in pyproject
    assert "docs/build_paper.py" in readme
    assert "--verify-manuscript" in reproduce
    assert "docs/whitepaper.pdf" in reproduce
    assert "upstream OS CSV omitted" in release_notes
    assert "generated PDF is a GitHub/Zenodo/arXiv release artifact" in release_notes
    assert "doi: 10.5281/zenodo.20368548" in citation
    assert "family-names: Cano Gregorio" in citation
    assert "given-names: Jose Antonio" in citation
    assert "license: MIT" in citation


def test_references_and_holt_scope() -> None:
    text = SOURCE.read_text("utf8")
    keys = re.findall(r"\\bibitem\{(.*?)\}", text)
    citations = re.findall(r"\\cite(?:\[[^]]*\])?\{(.*?)\}", text)
    assert len(keys) == len(set(keys)) == 13
    assert "bft" in keys and "1908.08613v3" in text and "10.1007/s00222-023-01199-0" in text
    assert set(keys) == {key for group in citations for key in group.split(",")}
    labels = re.findall(r"\\label\{(.*?)\}", text)
    assert set(re.findall(r"\\(?:eq)?ref\{(.*?)\}", text)) <= set(labels)
    assert len(labels) == len(set(labels))
    assert r"g\le 2p_1" in text and r"\Delta H(p)=[p^2,q^2]" in text
    assert "different rates" in text and "fade asymptotically" in text
    assert "single-height audit does not establish either property" in text


def test_w19_table_and_abstract_match_locked_results() -> None:
    def archived(name):
        return json.loads((DOCS / "ast019_e02" / f"{name}.json").read_text("utf8"))

    text = SOURCE.read_text("utf8")
    abstract = text.split(r"\end{abstract}")[0]
    section = text.split(r"\label{sec:prospective}")[1].split(r"\section{")[0]
    uncertainty = archived("uncertainty")
    primary, = [d for d in uncertainty["designs"] if d["length"] == 5]
    for key in ("P1", "P2"):
        mean = sum(map(Decimal, uncertainty[key]["nats"])) / 2
        point = f"{mean:+.12f}"
        limits = primary[key]
        unit = Decimal("1e-12")
        lo = Decimal(limits["lower"][0]).quantize(unit, rounding=ROUND_FLOOR)
        hi = Decimal(limits["upper"][1]).quantize(unit, rounding=ROUND_CEILING)
        row, = [line for line in section.splitlines() if line.startswith(key)]
        assert point in abstract and point in row
        assert f"[{lo:+.12f},{hi:+.12f}]" in row
    for model in ("CHL1", "CHL2", "hybrid"):
        loss = sum(map(Decimal, archived("scores")[model]["nats"])) / 2
        assert f"{loss:.9f}" in section
    coverage = archived("coverage")
    for key in ("primes", "complete", "eligible", "unavailable", "outside"):
        assert f"{coverage[key]:,}".replace(",", "{,}") in section
    assert f"{100 * coverage['coverage']:.4f}" in abstract


def test_frozen_table_verification(tmp_path: Path) -> None:
    data = "% Source: outputs/a.csv\n% Source-SHA256: abc\nX & 1\n"
    source = tmp_path / "paper.tex"
    source.write_text("% BEGIN TABLE: tab\n" + data + "% END TABLE: tab\n", "utf8")
    frag = tmp_path / "tab.tex"
    data = data.replace("outputs/", tmp_path.as_posix() + "/")
    frag.write_text(data, "utf8")
    build_tables.verify_manuscript(source, [frag], tmp_path)
    for changed in [data.replace("abc", "xyz"), data.replace("& 1", "& 2")]:
        frag.write_text(changed, "utf8")
        with pytest.raises(build_tables.TableBuildError, match="mismatch"):
            build_tables.verify_manuscript(source, [frag], tmp_path)


def test_rc2_and_swapped_images_are_rejected(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(paper, "DOCS", tmp_path)
    images = tmp_path / "figures"
    images.mkdir()
    first = images / "fig_construction_chain.pdf"
    for metadata in [b"/Title (CHL2 figure 1: fig:construction_chain) /Subject (RC2)",
                     b"/Title (CHL2 figure 2: fig:tuple_anatomy) /Subject (" +
                     paper.build_figures.FIGURE_SUBJECT.encode() + b")"]:
        first.write_bytes(b"%PDF-1.4\n" + metadata)
        with pytest.raises(ValueError, match="Stale or mismatched"):
            paper.check_source()


@pytest.mark.parametrize("line", [
    "There were undefined references", "Citation 'abc' undefined",
    "There were multiply-defined labels", r"Overfull \hbox", r"Overfull \vbox",
    "Missing character: x",
])
def test_log_rejections(line: str) -> None:
    assert paper.log_problems(line) == [line]


def test_failed_compile_preserves_previous_pdf(tmp_path: Path, monkeypatch) -> None:
    pdf = tmp_path / "whitepaper.pdf"
    pdf.write_bytes(b"previous")
    monkeypatch.setattr(paper, "PDF", pdf)
    monkeypatch.setattr(paper, "DOCS", tmp_path)
    monkeypatch.setattr(paper, "check_source", lambda: [])
    monkeypatch.setattr(subprocess, "run", lambda *a, **kw: subprocess.CompletedProcess(
        a, 1, stdout="TeX failure", stderr=""))
    with pytest.raises(RuntimeError, match="unchanged"):
        paper.compile_paper("pdflatex")
    assert pdf.read_bytes() == b"previous"
    assert (tmp_path / "whitepaper.log").read_text("utf8") == "TeX failure"
    assert not list(tmp_path.glob(".chl2-*"))
