#!/usr/bin/env python3
"""Render the new main-text figures for manuscripts v14-v15 (podocyte layer, K0, G1, G2).

Figures 1-2 and supplementary S1 are the existing outputs of plot_results.py.
Figures 3-4 read result tables directly (2026-08-11 run and the K0 stage).
Figures 5-6 read the G1/G2 values transcribed from the locked 2026-10-06 report
(figures/clinical_renal_axes_cross_mission/v14/source_data/), because the G1/G2
run directory is gitignored and was produced on another machine.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


REPO = Path(__file__).resolve().parents[2]
DEFAULT_RESULTS = REPO / "data/archive/results/run_20260811_clinical_renal_axes_cross_mission"
DEFAULT_K0 = REPO / "data/results/podocyte_scaffold_specificity"
DEFAULT_FIGURES = REPO / "figures/clinical_renal_axes_cross_mission/v14"
P_FW = r"$p_{\mathrm{FW}}$"  # max-|T| family-wise adjusted p, as in the manuscript text

MISSIONS = ["OSD-102", "OSD-163", "OSD-253", "OSD-462", "OSD-771"]
MISSION_COLORS = {
    "OSD-102": "#4C78A8",
    "OSD-163": "#F58518",
    "OSD-253": "#54A24B",
    "OSD-462": "#E45756",
    "OSD-771": "#7A5195",
}
PODOCYTE = "#7A5195"
STRUCTURAL = "#4C78A8"
DIFFERENCE = "#54A24B"
MUTED = "#9E9E9E"
CANONICAL = ["Nphs1", "Nphs2", "Wt1", "Podxl", "Synpo", "Ptpro", "Col4a3", "Myo1e", "Crb2"]


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 160,
            "savefig.dpi": 300,
        }
    )


def _save(fig: plt.Figure, output: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    for suffix in (".png", ".svg", ".pdf"):
        fig.savefig(output.with_suffix(suffix), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _zero(ax: plt.Axes, vertical: bool = True) -> None:
    if vertical:
        ax.axvline(0, color="#777777", linewidth=0.8, linestyle="--")
        ax.grid(axis="x", color="#EEEEEE", linewidth=0.6)
    else:
        ax.axhline(0, color="#777777", linewidth=0.8, linestyle="--")
        ax.grid(axis="y", color="#EEEEEE", linewidth=0.6)


def _tag(ax: plt.Axes, letter: str) -> None:
    ax.text(-0.02, 1.04, letter, transform=ax.transAxes, fontsize=12, fontweight="bold", ha="right")


def _read_source(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment="#")


def podocyte_program(results: Path, figures: Path) -> None:
    meta = pd.read_csv(results / "compartment_context_meta_results.tsv", sep="\t").set_index("axis")
    missions = pd.read_csv(results / "compartment_context_mission_effects.tsv", sep="\t")
    genes = pd.read_csv(results / "podocyte_gene_coherence_meta.tsv", sep="\t")
    disjoint = pd.read_csv(
        results / "disjoint_podocyte_family/compartment_context_meta_results.tsv", sep="\t"
    ).set_index("axis")
    c3h = pd.read_csv(
        results / "disjoint_podocyte_family_c3h/compartment_context_meta_results.tsv", sep="\t"
    ).set_index("axis")

    fig, panels = plt.subplots(1, 3, figsize=(14.5, 4.6), gridspec_kw={"width_ratios": [1.15, 1.0, 1.15]})

    # (a) mission effects, podocyte HS versus the broad structural control.
    ax = panels[0]
    sets = [
        ("podocyte__high_specificity", "Podocyte high-specificity (157)", PODOCYTE, -0.14),
        ("broad_structural_scaffold_control__all", "Broad structural control (488)", STRUCTURAL, 0.14),
    ]
    for axis, label, color, offset in sets:
        rows = missions[missions["axis"] == axis].set_index("mission").loc[MISSIONS]
        y = np.arange(len(MISSIONS)) + offset
        ax.errorbar(
            rows["estimate"], y, xerr=1.96 * rows["standard_error"], fmt="o", color=color,
            ecolor=color, capsize=2, markersize=4.5, linewidth=1.1, label=label,
        )
        pooled = meta.loc[axis]
        yp = len(MISSIONS) + 0.4 + offset
        ax.errorbar(
            pooled["estimate"], yp,
            xerr=[[pooled["estimate"] - pooled["ci_low_mkh"]], [pooled["ci_high_mkh"] - pooled["estimate"]]],
            fmt="D", color=color, ecolor=color, capsize=2, markersize=6, linewidth=1.8,
        )
    ax.set_yticks(list(range(len(MISSIONS))) + [len(MISSIONS) + 0.4])
    ax.set_yticklabels(MISSIONS + ["Pooled (mHK)"])
    ax.axhline(len(MISSIONS) - 0.3, color="#D9D9D9", linewidth=0.8)
    ax.invert_yaxis()
    _zero(ax)
    ax.set_xlabel("Hedges g (flight − ground; higher marker abundance →)")
    ax.set_title("Mission-level effects")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), frameon=False, fontsize=7.5, ncol=2)
    _tag(ax, "a")

    # (b) gene-level coherence over the genes observable in all five missions.
    ax = panels[1]
    full = genes[genes["n_missions"] == 5]
    g = full["pooled_hedges_g"]
    ax.hist(g, bins=np.arange(-1.5, 1.6, 0.1), color="#C9B8DB", edgecolor="white")
    _zero(ax)
    for name in CANONICAL:
        hit = full[full["gene"] == name]
        if not hit.empty:
            ax.plot(hit["pooled_hedges_g"], [-0.6], marker="|", color=PODOCYTE, markersize=9, clip_on=False)
    n_pos = int((g > 0).sum())
    n_four = int((full["n_positive_missions"] >= 4).sum())
    n_five = int((full["n_positive_missions"] == 5).sum())
    ax.text(
        0.02, 0.97,
        f"{n_pos}/{len(full)} genes with positive pooled g\n{n_four} positive in ≥4 missions\n{n_five} positive in all 5",
        transform=ax.transAxes, va="top", fontsize=7.5,
    )
    ax.text(0.98, 0.55, "ticks below axis:\ncanonical podocyte genes", transform=ax.transAxes,
            va="top", ha="right", fontsize=7, color=PODOCYTE)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Per-gene pooled Hedges g (descriptive, uncorrected)")
    ax.set_ylabel("Genes")
    ax.set_title("Distributed across genes")
    _tag(ax, "b")

    # (c) canonical-core exclusion and the C3H/HeJ arm swap.
    ax = panels[2]
    variants = [
        ("Primary 157-gene set", meta.loc["podocyte__high_specificity"]),
        ("− 6 barrier-core genes", disjoint.loc["podocyte__high_specificity_disjoint_barrier_core"]),
        ("− 7 genes (core + Podxl)", disjoint.loc["podocyte__high_specificity_disjoint_barrier_expanded"]),
        ("− 6 core; OSD-253 C3H/HeJ arm", c3h.loc["podocyte__high_specificity_disjoint_barrier_core"]),
    ]
    for i, (label, row) in enumerate(variants):
        ax.errorbar(
            row["estimate"], i,
            xerr=[[row["estimate"] - row["ci_low_mkh"]], [row["ci_high_mkh"] - row["estimate"]]],
            fmt="o", color=PODOCYTE, ecolor=PODOCYTE, capsize=2, markersize=5, linewidth=1.2,
        )
        ax.text(1.02, i, f"{P_FW} {row['max_t_fwer']:.3f}\nI² {row['i_squared']:.0f}%",
                transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    ax.set_yticks(range(len(variants)))
    ax.set_yticklabels([v[0] for v in variants])
    ax.invert_yaxis()
    _zero(ax)
    ax.set_xlabel("Pooled Hedges g (mHK 95% CI)")
    ax.set_title("Canonical barrier-core exclusion")
    _tag(ax, "c")

    fig.tight_layout()
    _save(fig, figures / "figure_3_podocyte_program")


def k0_specificity(k0: Path, source: Path, figures: Path) -> None:
    scores = pd.read_csv(k0 / "podocyte_scaffold_scores.tsv", sep="\t")
    coverage = pd.read_csv(k0 / "podocyte_scaffold_coverage.tsv", sep="\t").set_index("mission")
    meta = pd.read_csv(k0 / "podocyte_scaffold_meta.tsv", sep="\t")
    meta = meta[meta["variance_type"] == "HC3"].set_index("model")
    schemes = _read_source(source / "k0_permutation_schemes.tsv").set_index("scheme")

    fig, panels = plt.subplots(1, 2, figsize=(12.5, 4.8), gridspec_kw={"width_ratios": [1.0, 1.15]})

    ax = panels[0]
    for mission in MISSIONS:
        rows = scores[scores["mission"] == mission]
        color = MISSION_COLORS[mission]
        flight = rows["condition"].str.upper().str.startswith("F")
        ax.scatter(rows.loc[flight, "structural_score"], rows.loc[flight, "podocyte_score"],
                   s=22, color=color, edgecolor=color, linewidth=0.8)
        ax.scatter(rows.loc[~flight, "structural_score"], rows.loc[~flight, "podocyte_score"],
                   s=22, facecolor="white", edgecolor=color, linewidth=0.9)
    handles = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=MISSION_COLORS[m], markersize=6,
               label=f"{m} (r = {coverage.loc[m, 'podocyte_structural_score_pearson_r']:.2f})")
        for m in MISSIONS
    ]
    handles += [
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#555555", markersize=6, label="flight"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor="#555555",
               markersize=6, label="ground"),
    ]
    ax.legend(handles=handles, frameon=False, fontsize=7, loc="upper left")
    ax.set_xlabel("Disjoint structural scaffold score (481 genes)")
    ax.set_ylabel("Podocyte high-specificity score (157 genes)")
    ax.set_title("Per-animal scores track each other within mission")
    ax.grid(color="#EEEEEE", linewidth=0.6)
    _tag(ax, "a")

    ax = panels[1]
    models = [
        ("P0_podocyte_unadjusted", "Podocyte, unadjusted (P0)", PODOCYTE),
        ("P1_podocyte_adjusted", "Podocyte | structural (P1)", PODOCYTE),
        ("S0_structural_unadjusted", "Structural, unadjusted (S0)", STRUCTURAL),
        ("S1_structural_adjusted", "Structural | podocyte (S1)", STRUCTURAL),
        ("D_direct_difference", "Podocyte − structural (D)", DIFFERENCE),
    ]
    for i, (model, label, color) in enumerate(models):
        row = meta.loc[model]
        adjusted = model.startswith(("P1", "S1"))
        ax.errorbar(
            row["estimate"], i,
            xerr=[[row["estimate"] - row["ci_low_mkh"]], [row["ci_high_mkh"] - row["estimate"]]],
            fmt="o", color=color if adjusted or model.startswith("D") else "white", ecolor=color,
            markeredgecolor=color, capsize=2, markersize=6, linewidth=1.3,
        )
    fl = schemes.loc["Freedman-Lane joint (primary)"]
    legacy = schemes.loc["legacy independent streams"]
    ax.text(
        0.99, 0.03,
        f"P1 {P_FW} over {{P1, S1, D}}\n"
        f"Freedman–Lane joint: {fl['baseline_map']:.4f} (baseline map), {fl['runner_up_map']:.4f} (runner-up)\n"
        f"legacy scheme: {legacy['baseline_map']:.4f}\n"
        "P1 pooled interval includes zero",
        transform=ax.transAxes, ha="right", va="bottom", fontsize=7,
        bbox={"facecolor": "white", "edgecolor": "#DDDDDD", "boxstyle": "round,pad=0.3"},
    )
    ax.set_yticks(range(len(models)))
    ax.set_yticklabels([m[1] for m in models])
    ax.set_ylim(len(models) + 0.9, -0.5)
    _zero(ax)
    ax.set_xlabel("Flight coefficient, score units (HC3; mHK 95% CI over 5 missions)")
    ax.set_title("Mutual adjustment (K0), blocked by mission")
    _tag(ax, "b")

    fig.tight_layout()
    _save(fig, figures / "figure_4_k0_structural_specificity")


def g1_robustness(source: Path, figures: Path) -> None:
    sens = _read_source(source / "g1_sensitivities.tsv")
    loso = _read_source(source / "g1_atlas_loso.tsv")
    topk = _read_source(source / "g1_leave_top_k.tsv")

    fig, panels = plt.subplots(1, 3, figsize=(15, 5.2), gridspec_kw={"width_ratios": [1.25, 1.0, 0.85]})

    ax = panels[0]
    for i, row in sens.iterrows():
        crosses = row["ci_low"] <= 0
        color = "black" if row["item"] == 0 else (MUTED if crosses else PODOCYTE)
        ax.errorbar(row["estimate"], i, xerr=[[row["estimate"] - row["ci_low"]], [row["ci_high"] - row["estimate"]]],
                    fmt="D" if row["item"] == 0 else "o", color=color, ecolor=color, capsize=2,
                    markersize=5, linewidth=1.1)
    ax.set_yticks(range(len(sens)))
    ax.set_yticklabels([f"{r.item}  {r.variant}" if r.item else r.variant for r in sens.itertuples()], fontsize=7.5)
    ax.invert_yaxis()
    _zero(ax)
    ax.set_xlabel("Pooled Hedges g (mHK 95% CI)")
    ax.set_title("Items 1–7: all retention gates met")
    ax.legend(handles=[
        Line2D([0], [0], marker="o", color="w", markerfacecolor=PODOCYTE, markersize=6, label="interval excludes 0"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=MUTED, markersize=6, label="interval crosses 0"),
    ], frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    _tag(ax, "a")

    ax = panels[1]
    for i, row in loso.iterrows():
        color = PODOCYTE if row["contributes_podocytes"] == "yes" else STRUCTURAL
        ax.errorbar(row["estimate"], i, xerr=[[row["estimate"] - row["ci_low"]], [row["ci_high"] - row["estimate"]]],
                    fmt="o", color=color, ecolor=color, capsize=2, markersize=5, linewidth=1.1)
        ax.text(1.02, i, f"J {row['jaccard_vs_full']:.2f}  {P_FW} {row['max_t_fwer']:.3f}",
                transform=ax.get_yaxis_transform(), va="center", fontsize=6.5)
    ax.axvline(0.689, color="#BBBBBB", linewidth=0.8, linestyle=":")
    ax.set_yticks(range(len(loso)))
    ax.set_yticklabels([f"− {s}" for s in loso["omitted_study"]])
    ax.invert_yaxis()
    _zero(ax)
    ax.set_xlabel("Pooled Hedges g, rebuilt marker set")
    ax.set_title("Item 8: leave one atlas study out\n(8/8 meet retention gate)")
    ax.legend(handles=[
        Line2D([0], [0], marker="o", color="w", markerfacecolor=PODOCYTE, markersize=6, label="omitted study has podocytes"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=STRUCTURAL, markersize=6, label="no podocytes"),
    ], frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2)
    _tag(ax, "b")

    ax = panels[2]
    ax.plot(topk["top_k_removed"], topk["estimate"], "-o", color=PODOCYTE, label="pooled g")
    ax.plot(topk["top_k_removed"], topk["ci_low"], "--s", color=MUTED, label="lower 95% bound")
    _zero(ax, vertical=False)
    ax.set_xlabel("Top positive contributors removed\n(of 145 contributing genes)")
    ax.set_ylabel("Hedges g")
    ax.set_title("Influence diagnostic (not a test)")
    ax.legend(frameon=False, fontsize=7)
    _tag(ax, "c")

    fig.tight_layout()
    _save(fig, figures / "figure_5_g1_robustness")


def g2_recovery(source: Path, figures: Path) -> None:
    pers = _read_source(source / "g2_persistence.tsv").set_index("target")
    sweep = _read_source(source / "g2_margin_sweep.tsv")
    context = _read_source(source / "g2_context.tsv")

    fig, panels = plt.subplots(1, 3, figsize=(15, 4.6), gridspec_kw={"width_ratios": [0.9, 1.0, 1.0]})
    colors = {"podocyte HS": PODOCYTE, "structural disjoint": STRUCTURAL, "podocyte - structural": DIFFERENCE}

    ax = panels[0]
    for target, color in colors.items():
        row = pers.loc[target]
        ax.plot([0, 1], [row["isst_g"], row["lar_g"]], "-o", color=color, label=target.replace(" - ", " − "))
    osd513 = context[context["context"] == "OSD-513 live return"].set_index("target")
    for target, color in colors.items():
        if target in osd513.index:
            ax.plot(2, osd513.loc[target, "estimate"], marker="^", color=color, linestyle="none", markersize=7)
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["RRRM-2\nISS-terminal", "RRRM-2\nlive return\n(32 d + 24 d Earth)", "OSD-513\n(descriptive)"])
    ax.set_xlim(-0.3, 2.4)
    _zero(ax, vertical=False)
    ax.set_ylabel("Arm-level Hedges g (flight − own ground)")
    ax.set_title("Per-arm shifts")
    ax.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.55, 1.0))
    _tag(ax, "a")

    ax = panels[1]
    for i, (target, color) in enumerate(colors.items()):
        row = pers.loc[target]
        ax.errorbar(row["interaction"], i,
                    xerr=[[row["interaction"] - row["interaction_ci_low"]], [row["interaction_ci_high"] - row["interaction"]]],
                    fmt="o", color=color, ecolor=color, capsize=2, markersize=6, linewidth=1.3)
        ax.text(1.02, i, f"FL p {row['fl_p']:.3f}\n{row['label']}", transform=ax.get_yaxis_transform(),
                va="center", fontsize=6.5)
    ax.set_yticks(range(len(colors)))
    ax.set_yticklabels([t.replace(" - ", " − ") for t in colors])
    ax.invert_yaxis()
    _zero(ax)
    ax.set_xlabel("θ_LAR − θ_ISS-T, score units (HC3 95% CI)")
    ax.set_title("Flight × arm interaction (OSD-771, n = 40)")
    _tag(ax, "b")

    ax = panels[2]
    for target, offset in (("podocyte HS", -0.02), ("structural disjoint", 0.02)):
        rows = sweep[sweep["target"] == target]
        x = rows["kappa"] + offset
        ax.errorbar(x, rows["margin"], yerr=[rows["margin"] - rows["ci90_low"], rows["ci90_high"] - rows["margin"]],
                    fmt="-o", color=colors[target], ecolor=colors[target], capsize=2, markersize=4.5, label=target)
    ax.axvline(0.5, color="#DDDDDD", linewidth=6, zorder=0)
    _zero(ax, vertical=False)
    ax.set_xlabel("κ, retained fraction tested\n(0.5 = preregistered primary)")
    ax.set_ylabel("Margin θ_LAR − κ·θ_ISS-T (90% CI)")
    ax.set_title("Margin sweep (secondary)")
    ax.legend(frameon=False, fontsize=7, loc="lower left")
    _tag(ax, "c")

    fig.tight_layout()
    _save(fig, figures / "figure_6_g2_recovery_persistence")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=DEFAULT_RESULTS)
    parser.add_argument("--k0", type=Path, default=DEFAULT_K0)
    parser.add_argument("--figures", type=Path, default=DEFAULT_FIGURES)
    args = parser.parse_args()
    source = args.figures / "source_data"
    _style()
    podocyte_program(args.results, args.figures)
    k0_specificity(args.k0, source, args.figures)
    g1_robustness(source, args.figures)
    g2_recovery(source, args.figures)
    print(f"wrote figures 3-6 to {args.figures}")


if __name__ == "__main__":
    main()
