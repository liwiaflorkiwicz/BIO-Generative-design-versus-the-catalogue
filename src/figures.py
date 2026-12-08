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
