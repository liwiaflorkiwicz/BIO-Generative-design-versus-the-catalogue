"""Shared plotting style and the stage-01 dataset-check figure.

Palette slots come from a validated categorical palette (checked for
colourblind separation, lightness band, chroma floor and contrast). Orange
sits below 3:1 against white, so any panel using it carries a legend —
identity is never conveyed by colour alone.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# Validated categorical slots (light mode, white surface).
SERIES_1 = "#257de0"   # blue
SERIES_2 = "#f47230"   # orange
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e6e6e6"
#: Sequential magnitude ramp: one hue, light -> dark. Never a rainbow.
SEQUENTIAL = "Blues"


def use_report_style() -> None:
    """Recessive axes, thin marks, text in neutral ink."""
    mpl.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": TEXT_SECONDARY,
        "axes.labelcolor": TEXT_PRIMARY,
        "axes.titlesize": 11,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "axes.linewidth": 0.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRID,
        "grid.linewidth": 0.7,
        "xtick.color": TEXT_SECONDARY,
        "ytick.color": TEXT_SECONDARY,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "legend.frameon": False,
        "legend.fontsize": 8.5,
        "font.size": 9.5,
    })


def dataset_check_figure(
    df: pd.DataFrame,
    inactives: pd.DataFrame,
    scaffold_counts: pd.Series,
    props: pd.DataFrame,
    out_path: Path,
    target: str = "CDK2",
) -> Path:
    """Three panels: potency, scaffold redundancy, property space."""
    use_report_style()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))

    # --- A. potency distribution, with the held-out inactives alongside ------
    ax = axes[0]
    bins = np.linspace(3.5, 10.0, 34)
    ax.hist(df["pIC50"], bins=bins, color=SERIES_1, alpha=0.9,
            label=f"Training set (n={len(df):,})")
    ax.hist(inactives["pIC50_upper_bound"], bins=bins, color=SERIES_2, alpha=0.75,
            label=f"Held-out inactives (n={len(inactives):,}, upper bound)")
    median = float(df["pIC50"].median())
    ax.axvline(median, color=TEXT_PRIMARY, linestyle="--", linewidth=1.2)
    # Label sits low against the axis so it cannot collide with the legend.
    ax.annotate(f"median {median:.2f}", xy=(median, ax.get_ylim()[1] * 0.42),
                xytext=(6, 0), textcoords="offset points",
                fontsize=8.5, color=TEXT_PRIMARY)
    ax.set(title=f"A  {target} potency", xlabel="pIC50", ylabel="Compounds")
    ax.legend(loc="upper right")

    # --- B. scaffold series sizes -------------------------------------------
    ax = axes[1]
    top = scaffold_counts.iloc[:20]
    singletons = int((scaffold_counts == 1).sum())
    ranks = range(1, len(top) + 1)
    ax.bar(ranks, top.values, color=SERIES_1, width=0.72)
    ax.set_xticks([1, 5, 10, 15, 20])          # ranks are integers, not 2.5
    ax.set(title="B  Largest scaffold series",
           xlabel="Bemis-Murcko scaffold (rank)", ylabel="Compounds sharing it")
    ax.annotate(
        f"{len(scaffold_counts):,} distinct scaffolds\n"
        f"{singletons:,} appear once\n"
        f"largest series: {int(top.iloc[0])} compounds",
        xy=(0.97, 0.93), xycoords="axes fraction", ha="right", va="top",
        fontsize=8.5, color=TEXT_SECONDARY)

    # --- C. property space, coloured by potency (sequential, one hue) -------
    ax = axes[2]
    sc = ax.scatter(props["MolWt"], props["MolLogP"], c=props["pIC50"],
                    cmap=SEQUENTIAL, s=13, linewidths=0.3, edgecolors="white",
                    vmin=float(props["pIC50"].quantile(0.02)),
                    vmax=float(props["pIC50"].quantile(0.98)))
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label("pIC50", fontsize=9)
    cb.outline.set_visible(False)
    ax.axvline(500, color=TEXT_SECONDARY, linestyle=":", linewidth=1)
    ax.axhline(5, color=TEXT_SECONDARY, linestyle=":", linewidth=1)
    ax.annotate("dotted: Lipinski MW 500 / logP 5", xy=(0.03, 0.96),
                xycoords="axes fraction", va="top",
                fontsize=8, color=TEXT_SECONDARY)
    ax.set(title="C  Property space", xlabel="Molecular weight (Da)",
           ylabel="cLogP")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


def qsar_figure(oof: dict, inactives_pred, train_pic50, ad_bins, cal_bins,
                cv_summary: dict, out_path: Path) -> Path:
    """Three panels: is it accurate, does it know when it isn't, can it be fooled."""
    use_report_style()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    pred, true = oof["pred"], oof["true"]

    # --- A. out-of-fold parity ---------------------------------------------
    ax = axes[0]
    ax.scatter(true, pred, s=9, alpha=0.35, color=SERIES_1, linewidths=0)
    lims = [min(true.min(), pred.min()) - 0.3, max(true.max(), pred.max()) + 0.3]
    ax.plot(lims, lims, "--", color=TEXT_PRIMARY, linewidth=1.1)
    rf = cv_summary["random_forest"]
    ax.set(xlim=lims, ylim=lims, title="A  Out-of-fold predictions",
           xlabel="Experimental pIC50", ylabel="Predicted pIC50")
    ax.annotate(f"R² = {rf['r2']['mean']:.3f} ± {rf['r2']['std']:.3f}\n"
                f"RMSE = {rf['rmse']['mean']:.3f} ± {rf['rmse']['std']:.3f}\n"
                f"ρ = {rf['spearman']['mean']:.3f}",
                xy=(0.04, 0.96), xycoords="axes fraction", va="top",
                fontsize=8.5, color=TEXT_SECONDARY)

    # --- B. calibration: does claimed uncertainty match real error? --------
    ax = axes[1]
    xs = [b["mean_predicted_sd"] for b in cal_bins]
    ys = [b["observed_rmse"] for b in cal_bins]
    lim = [0, max(xs + ys) * 1.15]
    ax.plot(lim, lim, "--", color=TEXT_PRIMARY, linewidth=1.1, label="perfectly calibrated")
    ax.plot(xs, ys, "o-", color=SERIES_1, linewidth=2, markersize=8, label="observed")
    ax.set(xlim=lim, ylim=lim, title="B  Uncertainty calibration",
           xlabel="Predicted sd across trees", ylabel="Observed RMSE in bin")
    ax.legend(loc="lower right")

    ax2 = ax.inset_axes([0.07, 0.62, 0.36, 0.33])
    lo = [f"{b['similarity_range'][0]:.2f}" for b in ad_bins]
    ax2.bar(range(len(ad_bins)), [b["mae"] for b in ad_bins], color=SERIES_2, width=0.7)
    ax2.set_xticks(range(len(ad_bins)))
    ax2.set_xticklabels(lo, fontsize=6.5)
    ax2.tick_params(labelsize=6.5)
    ax2.set_title("MAE by Tanimoto to train", fontsize=7, pad=2)
    ax2.grid(False)

    # --- C. can it be fooled? ----------------------------------------------
    ax = axes[2]
    bins = np.linspace(3.5, 10, 34)
    ax.hist(train_pic50, bins=bins, color=SERIES_1, alpha=0.85,
            label=f"Training actives (n={len(train_pic50):,})", density=True)
    ax.hist(inactives_pred, bins=bins, color=SERIES_2, alpha=0.8,
            label=f"Predicted, known inactives (n={len(inactives_pred):,})", density=True)
    ax.axvline(float(np.median(train_pic50)), color=TEXT_PRIMARY,
               linestyle="--", linewidth=1.1)
    ax.set(title="C  Known inactives are scored as average",
           xlabel="pIC50 (measured for actives, predicted for inactives)",
           ylabel="Density")
    ax.legend(loc="upper left", fontsize=7.5)
    ax.annotate(f"mean predicted {np.mean(inactives_pred):.2f}\n"
                f"vs measured bound ≤ 4.84",
                xy=(0.97, 0.55), xycoords="axes fraction", ha="right",
                fontsize=8, color=TEXT_SECONDARY)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path


GROUP_COLOURS = {
    "catalogue": SERIES_1,
    "generative": SERIES_2,
    "known_actives": "#4a4a4a",
    "known_inactives": "#b0b0b0",
}
GROUP_LABELS = {
    "catalogue": "Catalogue (Arm A)",
    "generative": "Generative (Arm B)",
    "known_actives": "Known actives",
    "known_inactives": "Known inactives",
}


def comparison_figure(docking: pd.DataFrame, tops: dict, judge: dict,
                      head_to_head: dict, out_path: Path) -> Path:
    """Three panels: is the judge usable, who wins, and was the model gamed."""
    import numpy as np
    use_report_style()
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.4))
    order = ["known_inactives", "catalogue", "generative", "known_actives"]
    rng = np.random.default_rng(0)

    # --- A. docking by group, controls included -----------------------------
    ax = axes[0]
    data = [docking.loc[docking["group"] == g, "affinity"].dropna().values
            for g in order]
    bp = ax.boxplot(data, positions=range(len(order)), widths=0.55,
                    patch_artist=True, showfliers=False,
                    medianprops=dict(color=TEXT_PRIMARY, linewidth=1.6),
                    whiskerprops=dict(color=TEXT_SECONDARY),
                    capprops=dict(color=TEXT_SECONDARY),
                    boxprops=dict(edgecolor=TEXT_SECONDARY, linewidth=0.8))
    for patch, g in zip(bp["boxes"], order):
        patch.set_facecolor(GROUP_COLOURS[g])
        patch.set_alpha(0.55)
    for i, (g, vals) in enumerate(zip(order, data)):
        if len(vals):
            ax.scatter(i + rng.uniform(-0.17, 0.17, len(vals)), vals, s=11,
                       color=GROUP_COLOURS[g], alpha=0.75, linewidths=0, zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([GROUP_LABELS[g].replace(" (", "\n(") for g in order],
                       fontsize=8)
    ax.set_ylabel("Vina affinity (kcal/mol)")
    ax.set_title("A  Docking score by group")
    ax.invert_yaxis()                       # more negative = better, so upward
    ax.annotate("better" + r" $\uparrow$", xy=(0.015, 0.95),
                xycoords="axes fraction", fontsize=8, color=TEXT_SECONDARY)
    verdict = "separates" if judge.get("judge_usable") else "does NOT separate"
    ax.annotate(f"actives vs inactives: {verdict}\n"
                f"p={judge.get('p_value', float('nan')):.3f}, "
                f"delta={judge.get('cliffs_delta', float('nan')):+.2f}",
                xy=(0.5, 0.03), xycoords="axes fraction", ha="center",
                fontsize=7.5, color=TEXT_SECONDARY)

    # --- B. what the QSAR promised vs what docking delivered ----------------
    ax = axes[1]
    for arm in ("catalogue", "generative"):
        sub = docking[docking["group"] == arm].dropna(subset=["affinity"])
        merged = tops[arm].merge(sub[["canonical_smiles", "affinity"]],
                                 on="canonical_smiles", how="inner")
        ax.scatter(merged["pred_pIC50"], merged["affinity"], s=26,
                   color=GROUP_COLOURS[arm], alpha=0.8, linewidths=0,
                   label=GROUP_LABELS[arm])
    ax.set(xlabel="QSAR predicted pIC50 (what each arm optimised)",
           ylabel="Vina affinity (kcal/mol)",
           title="B  Promise versus delivery")
    ax.invert_yaxis()
    ax.legend(loc="lower left", fontsize=8)

    # --- C. novelty ---------------------------------------------------------
    ax = axes[2]
    bins = np.linspace(0, 1, 26)
    for arm in ("catalogue", "generative"):
        ax.hist(tops[arm]["max_sim_to_train"], bins=bins, alpha=0.72,
                color=GROUP_COLOURS[arm], label=GROUP_LABELS[arm])
    ax.axvline(0.30, color=TEXT_PRIMARY, linestyle="--", linewidth=1.1)
    # Kept clear of the legend in the upper left, which it collided with.
    ax.annotate("applicability-domain\nthreshold (0.30)", xy=(0.33, 0.58),
                xycoords=("data", "axes fraction"), fontsize=7.5,
                color=TEXT_SECONDARY)
    ax.set(xlabel="Tanimoto to nearest training molecule",
           ylabel="Molecules in Top 50",
           title="C  How novel is each shortlist?")
    ax.legend(loc="upper left", fontsize=8)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out_path
