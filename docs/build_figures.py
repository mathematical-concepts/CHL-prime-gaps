#!/usr/bin/env python3
"""Generate the twelve CHL2 figures from research CSVs and conceptual definitions.

Run after the research-data instructions in the repository root README.md:
    python docs/build_figures.py
Then compile with:
    python docs/build_paper.py

The LaTeX source supplies figure filenames and labels only, never numerical data.
No CSV or figure is inferred from tables, screenshots, or a previous PDF.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path
import re
import statistics
import sys
import tempfile
from typing import Callable

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
TEX = DOCS / "whitepaper.tex"
CHL1 = "CHL1_ratio_only_cond_eta"
CHL2 = "CHL2_path_excl_cond_eta"
STRATA = {
    "ALL": r"$S_{\mathrm{all}}$",
    "LOW_ONLY_LE58": r"$S_{\mathrm{dense}}$",
    "MID_59_120": r"$S_{\mathrm{trans}}$",
    "MID_121_240": r"$S_{121:240}$",
    "MID_121_400": r"$S_{121:400}$",
    "NO_58": r"$S_{>58}$",
    "NO_120": r"$S_{>120}$",
    "NO_240": r"$S_{>240}$",
}
G2_LABELS = [
    r"$B^{(g_2)}_{\mathrm{all}}$", r"$B^{(g_2)}_{\leq58}$",
    r"$B^{(g_2)}_{59:120}$", r"$B^{(g_2)}_{121:240}$",
    r"$B^{(g_2)}_{121:400}$", r"$B^{(g_2)}_{>58}$",
    r"$B^{(g_2)}_{>120}$", r"$B^{(g_2)}_{>240}$",
]
HORIZONS = (31, 47, 61, 73)
MODULI = (3, 5, 7, 11, 13)
FIGURE_SUBJECT = "Research CSV data at stored precision; conceptual diagrams defined in code."
EFFECTS = ("H", "R", "P", "H:R", "H:P", "R:P", "H:R:P")
HRP_MODELS = {
    "ROW_MASK_ETA": (0, 0, 0), "H2_COND_ETA": (1, 0, 0),
    "CHL1": (0, 1, 0), "PATH_ONLY_ETA": (0, 0, 1),
    "CG_MARKOV_ETA": (1, 1, 0), "CG_PATH_ETA": (1, 0, 1),
    "CHL2": (0, 1, 1), "CG_MARKOV_PATH_ETA": (1, 1, 1),
}
# The six numerical inputs. Paths are relative to the research outputs root.
SOURCES = {
    "blocks": "v2_release_chl2_main/chl2_metrics_by_block.csv",
    "sweep": "v2_release_chl2_y_sweep/chl2_y_sweep_gains.csv",
    "wave": "v2_release_chl4d2_gap_population_bias/chl4d2_scale_wave_summary.csv",
    "orientation": "v2_release_chl4d5_orientation_lift_os_replacement/chl2_os_old_direct_vs_oriented.csv",
    "ranking": "v2_release_chl2_factor_compatibility/chl2_factor_model_summary.csv",
    "effects": "v2_release_chl2_factor_compatibility/chl2_factorial_effects_summary.csv",
}


def without_comments(source: str) -> str:
    return re.sub(r"(?<!\\)%[^\n]*", "", source)


def read_csv(path: Path, required: tuple[str, ...]) -> list[dict[str, str]]:
    """Read UTF-8 CSVs strictly; never fill absent columns or substitute rows."""
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        header = reader.fieldnames
        if not header or len(header) != len(set(header)):
            raise ValueError(f"Missing or duplicate CSV headers: {path}")
        missing = set(required) - set(header)
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        rows = []
        for line, row in enumerate(reader, start=2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{line}: malformed CSV row")
            rows.append({key: value.strip() for key, value in row.items()})
    if not rows:
        raise ValueError(f"Empty CSV: {path}")
    return rows


def finite(row: dict[str, str], key: str) -> float:
    try:
        value = float(row[key])
    except (KeyError, ValueError) as exc:
        raise ValueError(f"Invalid number in {key}: {row.get(key)!r}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number in {key}: {row[key]!r}")
    return value


def integer(row: dict[str, str], key: str) -> int:
    value = finite(row, key)
    if not value.is_integer():
        raise ValueError(f"Expected integer {key}, received {row[key]!r}")
    return int(value)


def block_id(text: str) -> int:
    # The public audits use integers or labels such as B01, never pooled ALL here.
    value = text[1:] if text.startswith("B") else text
    if not re.fullmatch(r"\d+(?:\.0+)?", value):
        raise ValueError(f"Invalid chronological block: {text!r}")
    return integer({"block": value}, "block")


def unique(rows: list[dict[str, str]], columns: tuple[str, ...], name: str) -> dict:
    result = {}
    for row in rows:
        key = tuple(row[column] for column in columns)
        if key in result:
            raise ValueError(f"Duplicate key in {name}: {key}")
        result[key] = row
    return result


def exact_keys(actual, expected, name: str) -> None:
    actual, expected = set(actual), set(expected)
    if actual != expected:
        raise ValueError(
            f"Incomplete or unexpected {name}. Missing={sorted(expected-actual)!r}; "
            f"unexpected={sorted(actual-expected)!r}"
        )


def load_data(outputs_root: Path) -> dict:
    """Select the published audit cells and aggregate without display rounding."""
    paths = {key: outputs_root / name for key, name in SOURCES.items()}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise ValueError(
            "Research CSVs are missing:\n  " + "\n  ".join(missing)
            + "\nFollow README.md in the repository root before docs/README.md."
            + "\nNo table-based or precomputed-image fallback is available."
        )
    data = {}
    # Figure 4: paired block gains, then an unweighted mean and sample SD.
    rows = read_csv(paths["blocks"], ("filter_name", "model", "block", "n_events", "loglik_sum"))
    rows = [row for row in rows if row["model"] in (CHL1, CHL2)]
    for row in rows:
        row["block"] = str(block_id(row["block"]))
    cells = unique(rows, ("filter_name", "model", "block"), "block metrics")
    exact_keys(cells, ((f, m, str(b)) for f in STRATA for m in (CHL1, CHL2)
                       for b in range(1, 11)), "CHL1/CHL2 block cells")
    means, deviations = [], []
    for filt in STRATA:
        values = []
        for b in range(1, 11):
            first, second = (cells[(filt, model, str(b))] for model in (CHL1, CHL2))
            n1, n2 = integer(first, "n_events"), integer(second, "n_events")
            if n1 <= 0 or n1 != n2:
                raise ValueError(f"Unpaired event masses in {filt}, block {b}: {n1}, {n2}")
            values.append((finite(second, "loglik_sum") - finite(first, "loglik_sum")) / n1)
        means.append(statistics.mean(values))
        deviations.append(statistics.stdev(values))
    data["gain"] = {"labels": list(STRATA.values()), "mean": means, "sd": deviations}

    # Figure 5: the CHL2-minus-CHL1 gain for each declared Y and stratum.
    rows = read_csv(paths["sweep"], ("Y", "filter", "model", "baseline", "delta_loglik_model_minus_baseline"))
    rows = [r for r in rows if r["model"] == CHL2 and r["baseline"] == CHL1]
    for row in rows:
        row["Y"] = str(integer(row, "Y"))
    cells = unique(rows, ("filter", "Y"), "Y sweep")
    exact_keys(cells, ((f, str(y)) for f in STRATA for y in HORIZONS), "Y-sweep cells")
    data["sweep"] = [[finite(cells[(f, str(y))], "delta_loglik_model_minus_baseline")
                      for y in HORIZONS] for f in STRATA]

    # Figures 6/7 use candidate-gap filters, NOT max(g1,g2) strata.
    wave_keys = ("D3_empirical_gap_population", "D3_chl2_gap_population", "D3_residual_gap_population")
    rows = read_csv(paths["wave"], ("filter", *wave_keys))
    cells = unique(rows, ("filter",), "gap-population scale wave")
    exact_keys(cells, ((f,) for f in STRATA), "gap-population filters")
    wave = [cells[(f,)] for f in STRATA]
    data["wave"] = {key: [finite(row, key) for row in wave] for key in wave_keys}
    for emp, model, residual in zip(*(data["wave"][key] for key in wave_keys)):
        if not math.isclose(emp-model, residual, rel_tol=1e-8, abs_tol=1e-11):
            raise ValueError("Inconsistent full-precision gap-population residual column")

    # Figures 8/9 require pooled ALL matrices, never averages of per-block KL.
    diag_keys = ("emp_diag", "old_diag_model", "oriented_diag_model")
    kl_keys = ("old_kl", "oriented_kl")
    rows = read_csv(paths["orientation"], ("block", "q", "old_model_label", "oriented_model_label",
                                                    *diag_keys, *kl_keys))
    rows = [r for r in rows if r["block"] == "ALL"]
    for row in rows:
        row["q"] = str(integer(row, "q"))
        if row["old_model_label"] != "absolute_prime_os_previous_gap_conditioned":
            raise ValueError("Wrong A08 direct control; the historical Table 4 fallback is not admissible")
        if row["oriented_model_label"] != "orientation_lift_chl2_gap_population":
            raise ValueError("Unexpected A08 orientation-lift model label")
    cells = unique(rows, ("q",), "pooled modular comparison")
    exact_keys(cells, ((str(q),) for q in MODULI), "pooled moduli")
    ordered = [cells[(str(q),)] for q in MODULI]
    data["orientation"] = {key: [finite(row, key) for row in ordered] for key in (*diag_keys, *kl_keys)}
    if any(not 0 <= value <= 1 for key in diag_keys for value in data["orientation"][key]):
        raise ValueError("Diagonal probabilities must lie in [0, 1]")
    if any(value < 0 for key in kl_keys for value in data["orientation"][key]):
        raise ValueError("KL values must be nonnegative")

    # Figure 10: the eight conditional H/R/P vertices on full support.
    rows = read_csv(paths["ranking"], ("filter", "model", "H", "R", "P", "loglik_per_event"))
    rows = [r for r in rows if r["filter"] == "ALL"]
    cells = unique(rows, ("model",), "H/R/P ranking")
    exact_keys(cells, ((m,) for m in HRP_MODELS), "H/R/P vertices")
    for row in rows:
        if tuple(integer(row, k) for k in ("H", "R", "P")) != HRP_MODELS[row["model"]]:
            raise ValueError(f"Invalid H/R/P factors for {row['model']}")
        finite(row, "loglik_per_event")
    rows.sort(key=lambda row: (-finite(row, "loglik_per_event"), row["model"]))
    best = finite(rows[0], "loglik_per_event")
    data["ranking"] = {"models": [row["model"] for row in rows],
                       "loss": [best-finite(row, "loglik_per_event") for row in rows]}

    # Figure 11: pooled factorial effects; no recomputation from rounded table rows.
    rows = read_csv(paths["effects"], ("filter", "effect", "pooled_effect_loglik_per_event"))
    rows = [r for r in rows if r["filter"] == "ALL"]
    cells = unique(rows, ("effect",), "H/R/P effects")
    exact_keys(cells, ((effect,) for effect in EFFECTS), "factorial effects")
    data["effects"] = [finite(cells[(effect,)], "pooled_effect_loglik_per_event") for effect in EFFECTS]
    return data


# Plot imports are deferred so --help works before installing Matplotlib.
plt = None
np = None
TwoSlopeNorm = None
FancyBboxPatch = None


def canvas(width: float, height: float, *, diagram: bool = False):
    fig, ax = plt.subplots(figsize=(width, height))
    if diagram:
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_axis_off()
        fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.01)
    return fig, ax


def box(ax, x, y, width, height, text, fontsize=10):
    ax.add_patch(FancyBboxPatch(
        (x - width / 2, y - height / 2), width, height,
        boxstyle="round,pad=0.007", fill=False, linewidth=1.0,
    ))
    ax.text(x, y, text, ha="center", va="center", fontsize=fontsize, linespacing=1.5)


def arrow(ax, start, end):
    ax.annotate("", xy=end, xytext=start,
                arrowprops={"arrowstyle": "->", "linewidth": 1.0})


def finish_plot(fig, ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout(pad=1.2)
    return fig


def zero_line(ax):
    ax.axhline(0, linewidth=0.8, linestyle=":", alpha=0.65)


def bar_values(ax, bars, values, fmt=".3g"):
    ax.bar_label(bars, labels=[format(v, fmt) for v in values], padding=4, fontsize=9)
    ax.margins(y=0.20)


def construction(_tables):
    fig, ax = canvas(10.0, 3.1, diagram=True)
    xs = np.linspace(0.105, 0.895, 5)
    texts = [
        "Static Hardy–Littlewood\ntriple weight",
        "Conditional ratio\n" + r"$R_Y(g_2\mid g_1)$",
        "No-interior survival\n" + r"$P=e^{-\Omega_Y^{\mathrm{path}}}$",
        "Row-normalized\nCHL2 gap kernel",
        "Valid-edge\norientation lift",
    ]
    labels = ["condition", "approximate\nexclusion", "anchor and\nnormalize", "diagnostic\nprojection"]
    for x, text in zip(xs, texts):
        box(ax, x, 0.43, 0.167, 0.35, text, fontsize=9)
    for i, label in enumerate(labels):
        arrow(ax, (xs[i] + 0.091, 0.43), (xs[i + 1] - 0.091, 0.43))
        ax.text((xs[i] + xs[i + 1]) / 2, 0.75, label,
                ha="center", va="bottom", fontsize=9)
    return fig


def tuple_anatomy(_tables):
    fig, ax = canvas(9.2, 3.0, diagram=True)
    left, middle, right = 0.10, 0.40, 0.90
    ax.plot([left, right], [0.52, 0.52], linewidth=1.0)
    for x, label in [
        (left, "$p_n$\n(position $0$)"),
        (middle, "$p_{n+1}$\n(position $g_1$)"),
        (right, "$p_{n+2}$\n(position $g_1+g_2$)"),
    ]:
        ax.plot(x, 0.52, marker="o", markersize=6)
        ax.text(x, 0.39, label, ha="center", va="top", fontsize=10)
    interior = np.linspace(middle + 0.07, right - 0.07, 6)
    ax.plot(interior, np.full_like(interior, 0.52), linestyle="None", marker="|", markersize=12)
    ax.text(0.66, 0.87, r"possible interior locations $g_1+u$", ha="center", fontsize=10)
    ax.annotate("", xy=(middle, 0.73), xytext=(left, 0.73),
                arrowprops={"arrowstyle": "|-|", "linewidth": 0.9})
    ax.text((left + middle) / 2, 0.86, r"$g_1$ observed", ha="center", fontsize=10)
    ax.annotate("", xy=(right, 0.18), xytext=(middle, 0.18),
                arrowprops={"arrowstyle": "|-|", "linewidth": 0.9})
    ax.text((middle + right) / 2, 0.04,
            r"$g_2$ candidate: no interior prime", ha="center", fontsize=10)
    return fig


def kernel_anatomy(_tables):
    fig, ax = canvas(10.4, 1.35, diagram=True)
    ax.text(0.08, 0.67, r"$P_Y^{\mathrm{CHL2}}\propto$", ha="center", fontsize=17)
    factors = [
        (0.24, r"$\mathbf{1}_{\mathrm{adm}}^{(3)}$", "hard support"),
        (0.45, r"$R_Y(g_2\mid g_1)$", "conditional HL"),
        (0.68, r"$e^{-\Omega_Y^{\mathrm{path}}}$", "no-interior survival"),
        (0.90, r"$e^{\eta_Y g_2}$", "scale anchor"),
    ]
    for x, formula, label in factors:
        ax.text(x, 0.66, formula, ha="center", fontsize=17)
        ax.annotate("", xy=(x + 0.082, 0.47), xytext=(x - 0.082, 0.47),
                    arrowprops={"arrowstyle": "|-|", "linewidth": 0.8})
        ax.text(x, 0.18, label, ha="center", fontsize=10)
    for x in [0.345, 0.565, 0.79]:
        ax.text(x, 0.67, r"$\cdot$", ha="center", fontsize=17)
    return fig


def gain(data):
    t = data["gain"]
    means, sd = t["mean"], t["sd"]
    if any(v < 0 for v in sd):
        raise ValueError("Block standard deviations must be nonnegative.")
    fig, ax = canvas(10.4, 5.5)
    x = np.arange(len(means))
    bars = ax.bar(x, means, yerr=sd, capsize=4, width=0.63, alpha=0.8)
    ax.set_xticks(x, t["labels"], rotation=20, ha="right")
    ax.set_ylabel(r"Block mean $\Delta\ell$ (nats per event)")
    ax.set_title("CHL2 gain over CHL1 across DS1 strata", pad=12)
    zero_line(ax)
    # Put labels beyond the uncertainty bars, not on the error bars.
    for i, (m, error) in enumerate(zip(means, sd)):
        ax.annotate(f"{m:.3g}", (i, m + error if m >= 0 else m - error),
                    xytext=(0, 6 if m >= 0 else -7), textcoords="offset points",
                    ha="center", va="bottom" if m >= 0 else "top", fontsize=9)
    ax.margins(y=0.16)
    return finish_plot(fig, ax)


def y_sweep(data):
    values = np.asarray(data["sweep"], dtype=float)
    norm = (TwoSlopeNorm(vmin=values.min(), vcenter=0, vmax=values.max())
            if values.min() < 0 < values.max() else None)
    fig, ax = canvas(7.4, 6.1)
    image = ax.pcolormesh(
        np.arange(5) - 0.5, np.arange(len(STRATA) + 1) - 0.5, values,
        shading="flat", alpha=0.22, rasterized=False,
        norm=norm,
    )
    ax.set_ylim(len(STRATA) - 0.5, -0.5)
    ax.set_xticks(range(4), [f"$Y={y}$" for y in HORIZONS])
    ax.set_yticks(range(len(STRATA)), list(STRATA.values()))
    for i in range(len(STRATA)):
        for j in range(4):
            ax.text(j, i, f"{values[i, j]:+.2e}", ha="center", va="center", fontsize=9)
    ax.set_xlabel("Truncation horizon")
    ax.set_ylabel("Likelihood stratum")
    ax.set_title("CHL2 minus CHL1 across truncation horizons", pad=12)
    colorbar = fig.colorbar(image, ax=ax, pad=0.04, label=r"$\Delta\ell$ (nats per event)")
    if colorbar.solids is not None:
        colorbar.solids.set_rasterized(False)
    fig.tight_layout(pad=1.2)
    return fig


def scale_wave(data):
    t = data["wave"]
    fig, ax = canvas(10.4, 5.5)
    x = np.arange(len(STRATA))
    ax.plot(x, t["D3_empirical_gap_population"], marker="o", linewidth=1.4, label="Empirical")
    ax.plot(x, t["D3_chl2_gap_population"], marker="s", linestyle="--", linewidth=1.4, label="CHL2")
    ax.set_xticks(x, G2_LABELS, rotation=22, ha="right")
    ax.set_xlabel(r"Candidate-gap filters (depend on $g_2$ only)")
    ax.set_ylabel(r"$D_3^{\mathrm{gap}}$")
    ax.set_title("Gap-population scale wave", pad=12)
    zero_line(ax)
    ax.legend()
    return finish_plot(fig, ax)


def scale_residual(data):
    t = data["wave"]
    fig, ax = canvas(10.4, 5.2)
    x = np.arange(len(STRATA))
    values = t["D3_residual_gap_population"]  # Read the full-precision residual from the research CSV.
    bars = ax.bar(x, values, alpha=0.8, width=0.65)
    ax.set_xticks(x, G2_LABELS, rotation=22, ha="right")
    ax.set_xlabel(r"Candidate-gap filters (depend on $g_2$ only)")
    ax.set_ylabel(r"$D_{3,\mathrm{emp}}^{\mathrm{gap}}-D_{3,\mathrm{CHL2}}^{\mathrm{gap}}$")
    ax.set_title("Residual gap-population scale wave", pad=12)
    zero_line(ax)
    bar_values(ax, bars, values)
    return finish_plot(fig, ax)


def orientation_diagonal(data):
    t = data["orientation"]
    fig, ax = canvas(8.9, 5.4)
    x = np.arange(len(MODULI))
    for offset, column, label in [(-0.25, "emp_diag", "Empirical"), (0, "old_diag_model", "Previous-gap control"),
                                   (0.25, "oriented_diag_model", "Orientation lift")]:
        values = t[column]
        if any(v < 0 or v > 1 for v in values):
            raise ValueError("Diagonal probabilities must lie in [0, 1].")
        ax.bar(x + offset, values, width=0.24, label=label)
    ax.set_xticks(x, [str(q) for q in MODULI])
    ax.set_xlabel(r"Prime modulus $q$")
    ax.set_ylabel("Mean diagonal probability")
    ax.set_title("Modular diagonal probability before and after lift", pad=12)
    ax.legend()
    return finish_plot(fig, ax)


def orientation_kl(data):
    t = data["orientation"]
    fig, ax = canvas(8.4, 5.2)
    x = np.arange(len(MODULI))
    for column, marker, ls, label in [("old_kl", "o", "-", "Previous-gap control"),
                                      ("oriented_kl", "s", "--", "Orientation lift")]:
        values = t[column]
        ax.plot(x, values, marker=marker, linestyle=ls, label=label)
    if all(v > 0 for key in ("old_kl", "oriented_kl") for v in t[key]):
        ax.set_yscale("log")
    ax.set_xticks(x, [str(q) for q in MODULI])
    ax.set_xlabel(r"Prime modulus $q$")
    ax.set_ylabel("Weighted KL (nats per transition)")
    ax.set_title("Modular KL on the pooled matrices", pad=12)
    ax.legend()
    return finish_plot(fig, ax)


def hrp_ranking(data):
    t = data["ranking"]
    loss = t["loss"]
    fig, ax = canvas(10.4, 5.7)
    y = np.arange(len(loss))
    bars = ax.barh(y, loss, height=0.62)
    ax.set_yticks(y, t["models"], fontsize=9)
    ax.invert_yaxis()
    ax.bar_label(bars, labels=[f"{v:.6f}" for v in loss], padding=4, fontsize=9)
    ax.margins(x=0.19)
    ax.set_xlabel("Log-likelihood loss from the best vertex (nats per event)")
    ax.set_title(r"H/R/P model ranking on $S_{\mathrm{all}}$", pad=12)
    return finish_plot(fig, ax)


def hrp_effects(data):
    fig, ax = canvas(9.1, 5.4)
    values = data["effects"]
    x = np.arange(len(EFFECTS))
    bars = ax.bar(x, values, width=0.64)
    ax.set_xticks(x, [f"${e}$" for e in EFFECTS])
    ax.set_ylabel("Factorial effect (nats per event)")
    ax.set_title(r"H/R/P main effects and interactions on $S_{\mathrm{all}}$", pad=12)
    zero_line(ax)
    bar_values(ax, bars, values, "+.3g")
    return finish_plot(fig, ax)


def reproduction(_data):
    fig, ax = canvas(10.0, 2.8, diagram=True)
    xs = [0.125, 0.375, 0.625, 0.875]
    texts = [
        "Prime stream and\nchronological pair counts",
        "Numerical evaluations\nunder the stated protocol",
        "Scientific CSV results\nand quantitative figures",
        "Mathematical manuscript\nwith reported evidence",
    ]
    for x, text in zip(xs, texts):
        box(ax, x, 0.50, 0.216, 0.43, text, fontsize=9)
    for first, second in zip(xs[:-1], xs[1:]):
        arrow(ax, (first + 0.116, 0.50), (second - 0.116, 0.50))
    return fig


# Order, filenames, and labels are the contract with whitepaper.tex.
# Captions and numbering are owned by LaTeX, not duplicated in the images.
FIGURES: tuple[tuple[str, str, Callable], ...] = (
    ("fig_construction_chain", "fig:construction_chain", construction),
    ("fig_tuple_anatomy", "fig:tuple_anatomy", tuple_anatomy),
    ("fig_kernel_anatomy", "fig:kernel_anatomy", kernel_anatomy),
    ("fig_chl2_chl1_gain", "fig:chl2-gain", gain),
    ("fig_y_sweep_heatmap", "fig:y-sweep", y_sweep),
    ("fig_scale_wave_d3", "fig:scale-wave-d3", scale_wave),
    ("fig_scale_wave_residual", "fig:scale-wave-residual", scale_residual),
    ("fig_orientation_lift_diagonal", "fig:orientation-diag", orientation_diagonal),
    ("fig_orientation_lift_kl", "fig:orientation-kl", orientation_kl),
    ("fig_hrp_model_ranking", "fig:hrp-ranking", hrp_ranking),
    ("fig_hrp_factorial_effects", "fig:hrp-effects", hrp_effects),
    ("fig_repro_pipeline", "fig:repro-pipeline", reproduction),
)


def validate(source: str) -> None:
    actual = []
    for m in re.finditer(r"\\begin\{figure\}(.*?)\\end\{figure\}", source, re.S):
        labels = re.findall(r"\\label\{([^{}]+)\}", m[1])
        files = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^{}]+)\}", m[1])
        if len(labels) != 1 or len(files) != 1:
            raise ValueError("Each figure must contain one PDF image and one LaTeX label.")
        actual.append((files[0], labels[0]))
    expected = [(f"figures/{stem}.pdf", label) for stem, label, _ in FIGURES]
    if actual != expected:
        raise ValueError(f"Figure filenames/order/labels differ from the script.\nExpected: {expected}\nFound: {actual}")
    tables = re.findall(r"\\begin\{table\}(.*?)\\end\{table\}", source, re.S)
    if len(tables) != 11 or r"\label{tab:w19}" not in tables[-1]:
        raise ValueError("Expected ten historical tables followed by the W19 contrasts.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outputs-root", default="outputs",
                        help="Research outputs root; relative paths are resolved from the repository root")
    args = parser.parse_args()
    outputs_root = Path(args.outputs_root).expanduser()
    if not outputs_root.is_absolute():
        outputs_root = ROOT / outputs_root
    try:
        # Validate all inputs before creating or replacing any figures.
        source = without_comments(TEX.read_text(encoding="utf-8"))
        validate(source)
        data = load_data(outputs_root)
        global plt, np, TwoSlopeNorm, FancyBboxPatch
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as pyplot
        import numpy
        from matplotlib.colors import TwoSlopeNorm as Norm
        from matplotlib.patches import FancyBboxPatch as Patch
        plt, np, TwoSlopeNorm, FancyBboxPatch = pyplot, numpy, Norm, Patch
        settings = {
            "font.family": "DejaVu Sans", "font.size": 11,
            "axes.titlesize": 12, "axes.labelsize": 11,
            "xtick.labelsize": 10, "ytick.labelsize": 10,
            "mathtext.fontset": "dejavusans", "text.usetex": False,
            "pdf.fonttype": 42, "ps.fonttype": 42,
        }
        # These are the final image files, staged for replacement only after
        # all twelve have been drawn successfully. No intermediate paper PDF.
        with tempfile.TemporaryDirectory(prefix=".chl2-figures-", dir=DOCS) as temp:
            staging = Path(temp)
            with matplotlib.rc_context(settings):
                for n, (stem, label, draw) in enumerate(FIGURES, start=1):
                    fig = draw(data)
                    try:
                        fig.savefig(staging / f"{stem}.pdf", format="pdf", metadata={
                            "Title": f"CHL2 figure {n}: {label}",
                            "Creator": "CHL2 build_figures.py",
                            "Subject": FIGURE_SUBJECT,
                            "CreationDate": None, "ModDate": None,
                        })
                    finally:
                        plt.close(fig)
            output = DOCS / "figures"
            output.mkdir(exist_ok=True)
            for n, (stem, label, _) in enumerate(FIGURES, start=1):
                target = output / f"{stem}.pdf"
                (staging / target.name).replace(target)
                print(f"Figure {n:2d}  {label:<28s}  {target.name}")
        print(f"\nGenerated twelve figures in {output}")
        print(f"Numerical inputs: six research CSVs under {outputs_root}")
        print('Next: python "' + str(DOCS / "build_paper.py") + '"')
        return 0
    except ImportError as exc:
        print(f"Missing plotting dependency: {exc}\nRun: python -m pip install matplotlib", file=sys.stderr)
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        print(f"Figure build failed: {exc}", file=sys.stderr)
        print("No missing data are inferred or replaced by manuscript numbers.", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
