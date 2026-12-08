"""Stage 06 — the head-to-head, and the statistics that make it a claim.

Three questions, in this order. The order matters: the second is worthless
if the first fails.

1. **Is the judge usable?** Do known actives dock better than known
   inactives? Docking is the independent arbiter of this whole project, but
   its scoring power is famously weak, and an arbiter that cannot separate a
   potent compound from a dead one cannot separate two arms either. This is
   tested *first*, and if it fails the head-to-head is reported with that
   caveat attached rather than quietly presented as a result.

2. **Which arm wins?** Catalogue versus generative on docking score, with a
   non-parametric test and an effect size, not a difference of means.

3. **Was the surrogate exploited?** The generative arm optimised the QSAR
   directly. If its QSAR advantage does not survive docking, the gap between
   those two numbers *is* the exploitation, measured.

Everything is non-parametric: n is 50 per arm, docking scores are bounded
and skewed, and nothing here needs normality.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

#: Docking affinities are negative and lower is better. Flipping the sign
#: once, here, keeps every comparison below in "higher = better" terms and
#: stops sign errors propagating into the conclusions.
def as_goodness(affinity: pd.Series | np.ndarray) -> np.ndarray:
    return -np.asarray(affinity, dtype=float)


def cliffs_delta(a, b) -> tuple[float, str]:
    """Rank-based effect size: P(a > b) - P(a < b), in [-1, 1].

    Reported instead of Cohen's d because it assumes nothing about the
    distributions and reads directly as "how often does one beat the other".
    Thresholds are Romano et al.'s conventional cut-offs.
    """
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return float("nan"), "undefined"
    diff = np.sign(a[:, None] - b[None, :])
    delta = float(diff.sum() / (len(a) * len(b)))
    size = abs(delta)
    label = ("negligible" if size < 0.147 else
             "small" if size < 0.33 else
             "medium" if size < 0.474 else "large")
    return delta, label


def bootstrap_ci(a, b, n_boot: int = 10_000, seed: int = 42) -> tuple[float, float, float]:
    """95% CI for the difference in means (a - b), by resampling."""
    rng = np.random.default_rng(seed)
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return float("nan"), float("nan"), float("nan")
    draws = np.array([rng.choice(a, len(a), replace=True).mean()
                      - rng.choice(b, len(b), replace=True).mean()
                      for _ in range(n_boot)])
    return float(a.mean() - b.mean()), float(np.percentile(draws, 2.5)), \
        float(np.percentile(draws, 97.5))


def compare_groups(df: pd.DataFrame, group_a: str, group_b: str,
                   value: str = "affinity") -> dict:
    """One group against another: test, effect size, interval.

    ``group_a`` is the one we are asking about; a positive delta means
    ``group_a`` docks better.
    """
    a = as_goodness(df.loc[df["group"] == group_a, value].dropna())
    b = as_goodness(df.loc[df["group"] == group_b, value].dropna())
    if len(a) == 0 or len(b) == 0:
        return {"a": group_a, "b": group_b, "n_a": len(a), "n_b": len(b),
                "error": "a group has no successfully docked ligands"}

    u, p = mannwhitneyu(a, b, alternative="two-sided")
    delta, label = cliffs_delta(a, b)
    diff, lo, hi = bootstrap_ci(a, b)
    return {
        "a": group_a, "b": group_b, "n_a": int(len(a)), "n_b": int(len(b)),
        # Report means back in kcal/mol, i.e. negative-is-better.
        "mean_a": round(float(-a.mean()), 3), "mean_b": round(float(-b.mean()), 3),
        "median_a": round(float(-np.median(a)), 3),
        "median_b": round(float(-np.median(b)), 3),
        "best_a": round(float(-a.max()), 3), "best_b": round(float(-b.max()), 3),
        "mean_difference_kcal": round(-diff, 3),
        "ci95_kcal": [round(-hi, 3), round(-lo, 3)],
        "mannwhitney_u": float(u), "p_value": float(p),
        "cliffs_delta": round(delta, 3), "effect_size": label,
        "significant_at_0.05": bool(p < 0.05),
    }


def validate_judge(df: pd.DataFrame) -> dict:
    """Can docking tell a known active from a known inactive?

    If it cannot, nothing downstream can be read as "arm X finds better
    molecules" -- only as "arm X finds molecules this scoring function
    likes". Reported either way, never suppressed.
    """
    result = compare_groups(df, "known_actives", "known_inactives")
    usable = bool(result.get("significant_at_0.05")
                  and result.get("cliffs_delta", 0) > 0)
    result["judge_usable"] = usable
    result["interpretation"] = (
        "Docking separates known actives from known inactives, so it is a "
        "meaningful arbiter for this target."
        if usable else
        "Docking does NOT separate known actives from known inactives on "
        "this target. Docking scores below rank molecules by what Vina's "
        "function rewards -- largely size and lipophilicity -- not by "
        "measured activity. Every comparison that follows must be read "
        "with that limitation, and no arm can be called 'better' on "
        "docking alone."
    )
    return result


def exploitation(top_tables: dict[str, pd.DataFrame], docking: pd.DataFrame) -> dict:
    """Does each arm's QSAR score predict its docking score?

    The generative arm optimised the QSAR directly; the catalogue arm merely
    ranked by it. If the generator's QSAR advantage evaporates under
    docking, the difference between those two gaps is the exploitation.
    """
    out = {}
    for arm, top in top_tables.items():
        sub = docking[docking["group"] == arm].dropna(subset=["affinity"])
        merged = top.merge(sub[["canonical_smiles", "affinity"]],
                           on="canonical_smiles", how="inner")
        if len(merged) < 3:
            out[arm] = {"n": int(len(merged)), "error": "too few docked to correlate"}
            continue
        rho, p = spearmanr(merged["pred_pIC50"], as_goodness(merged["affinity"]))
        out[arm] = {
            "n": int(len(merged)),
            "mean_pred_pIC50": round(float(merged["pred_pIC50"].mean()), 3),
            "mean_affinity": round(float(merged["affinity"].mean()), 3),
            # Positive rho = the QSAR and docking agree on what is good.
            "spearman_qsar_vs_docking": round(float(rho), 3),
            "p_value": float(p),
        }
    return out


def profile(top: pd.DataFrame, arm: str) -> dict:
    """The multi-criteria view, because docking score alone is not a verdict."""
    return {
        "arm": arm, "n": int(len(top)),
        "mean_pred_pIC50": round(float(top["pred_pIC50"].mean()), 3),
        "mean_QED": round(float(top["QED"].mean()), 3),
        "mean_SA": round(float(top["SA"].mean()), 3),
        "mean_MolWt": round(float(top["MolWt"].mean()), 1),
        "mean_LogP": round(float(top["LogP"].mean()), 2),
        "mean_sim_to_train": round(float(top["max_sim_to_train"].mean()), 3),
        "max_sim_to_train": round(float(top["max_sim_to_train"].max()), 3),
        "distinct_scaffolds": int(top["scaffold"].nunique()),
        "scaffold_diversity": round(float(top["scaffold"].nunique() / len(top)), 3),
        "fraction_in_domain": round(float(top["in_domain"].mean()), 3),
    }
