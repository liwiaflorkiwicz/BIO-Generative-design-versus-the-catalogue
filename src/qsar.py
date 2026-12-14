"""Stage 02 — the scoring function shared by both arms.

This single model is the budget both arms spend and the objective both arms
optimise against. It must therefore be (a) honestly evaluated, (b) able to say
when it does not know, and (c) frozen before either arm runs.

Three things the first attempt did not do:

1. **Repeated scaffold-grouped cross-validation** instead of one split. Its
   single split sorted scaffold groups largest-first and poured them into
   train until 80% was full, which left a test set of 565 compounds in 565
   scaffolds -- every singleton, a worst-case extrapolation set -- and an
   R^2 of 0.42 with no error bar.
2. **More than one model family**, selected on cross-validation.
3. **Uncertainty and an applicability domain.** Without them, "the generator
   exploited the scoring function" is an assertion. With them it is a
   measurement.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import spearmanr
from sklearn.dummy import DummyRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, r2_score, root_mean_squared_error

from . import config


def model_zoo(seed: int = config.SEED) -> dict:
    """The scoring function, and the floor it must beat.

    Deliberately one model. Random Forest on ECFP4 is the standard QSAR
    choice for binary fingerprints and is hard to beat on this kind of data;
    more importantly, "which regressor wins" is not this project's question,
    and each extra candidate adds untuned hyperparameters to defend without
    changing the answer to the question that is being asked.

    The forest also earns its place for a specific reason: the spread across
    its trees is a free per-molecule uncertainty, and the whole
    model-exploitation analysis depends on having one.

    ``dummy_mean`` is not a competing model -- it is the floor that shows
    whether any signal is being learned at all (Checkpoint 1's "baseline
    method and its first number").
    """
    return {
        "dummy_mean": DummyRegressor(strategy="mean"),
        "random_forest": RandomForestRegressor(
            n_estimators=500, max_features=0.3, min_samples_leaf=2,
            n_jobs=-1, random_state=seed),
    }


def scaffold_folds(scaffold_list, n_splits: int = 5, n_repeats: int = 3,
                   seed: int = config.SEED):
    """Grouped CV where no Bemis-Murcko scaffold spans train and test.

    Analogue series are assigned whole to one fold. A random split would put
    near-identical analogues on both sides and inflate R^2 by rewarding
    memorisation of cores rather than transferable structure-activity
    relationships.

    Repeating with reshuffled group assignment gives an error bar, which one
    fixed split cannot.

    Yields ``(repeat, fold, train_idx, test_idx)``.
    """
    scaffold_arr = np.asarray(scaffold_list, dtype=object)
    groups = {}
    for idx, s in enumerate(scaffold_arr):
        groups.setdefault(s, []).append(idx)
    group_keys = list(groups)

    for repeat in range(n_repeats):
        rng = np.random.default_rng(seed + repeat)
        order = rng.permutation(len(group_keys))
        # Greedy balance: largest groups first into the lightest fold.
        sizes = np.zeros(n_splits, dtype=int)
        assignment: list[list[int]] = [[] for _ in range(n_splits)]
        for gi in sorted(order, key=lambda i: -len(groups[group_keys[i]])):
            target = int(np.argmin(sizes))
            members = groups[group_keys[gi]]
            assignment[target].extend(members)
            sizes[target] += len(members)
        for fold in range(n_splits):
            test_idx = np.array(sorted(assignment[fold]), dtype=int)
            train_idx = np.array(
                sorted(i for f in range(n_splits) if f != fold for i in assignment[f]),
                dtype=int)
            yield repeat, fold, train_idx, test_idx


def evaluate(y_true, y_pred) -> dict:
    # A constant predictor (the floor) has no rank correlation to report.
    if len(y_true) > 2 and np.std(y_pred) > 0:
        rho = spearmanr(y_true, y_pred).statistic
    else:
        rho = float("nan")
    return {
        "r2": float(r2_score(y_true, y_pred)),
        "rmse": float(root_mean_squared_error(y_true, y_pred)),
        "mae": float(mean_absolute_error(y_true, y_pred)),
        "spearman": float(rho),
    }


def cross_validate(X, y, scaffold_list, *, n_splits: int = 5, n_repeats: int = 3,
                   seed: int = config.SEED, verbose: bool = True) -> dict:
    """Repeated scaffold-grouped CV over the whole model zoo."""
    folds = list(scaffold_folds(scaffold_list, n_splits, n_repeats, seed))
    results: dict[str, list[dict]] = {name: [] for name in model_zoo(seed)}

    for repeat, fold, train_idx, test_idx in folds:
        for name, model in model_zoo(seed).items():
            model.fit(X[train_idx], y[train_idx])
            scores = evaluate(y[test_idx], model.predict(X[test_idx]))
            scores.update(repeat=repeat, fold=fold, n_test=len(test_idx))
            results[name].append(scores)
        if verbose:
            print(f"  repeat {repeat} fold {fold}: "
                  f"train {len(train_idx):>5} test {len(test_idx):>5}")

    summary = {}
    for name, runs in results.items():
        summary[name] = {
            metric: {
                "mean": float(np.mean([r[metric] for r in runs])),
                "std": float(np.std([r[metric] for r in runs])),
            }
            for metric in ("r2", "rmse", "mae", "spearman")
        }
        summary[name]["n_folds"] = len(runs)
    return {"summary": summary, "per_fold": results,
            "n_splits": n_splits, "n_repeats": n_repeats}


def rank_models(summary: dict, metric: str = "rmse") -> list[tuple[str, float]]:
    """Candidate models by CV metric, best first (the floor is excluded)."""
    scored = [(n, s[metric]["mean"]) for n, s in summary.items() if n != "dummy_mean"]
    return sorted(scored, key=lambda kv: kv[1])


def calibrate_uncertainty(pred_std, abs_error) -> dict:
    """Is the forest's confidence worth anything?

    Per-tree spread is only useful if it tracks real error. Two checks:

    * **ranking** -- Spearman between predicted spread and actual error. If
      this is near zero the uncertainty is decorative.
    * **coverage** -- how often the true value falls inside the nominal 95%
      interval. Forest spread is known to be over-confident, so this is
      usually below 0.95; the returned ``scale`` is the factor that makes the
      interval honest, and it is applied downstream rather than ignored.
    """
    pred_std = np.asarray(pred_std, dtype=float)
    abs_error = np.asarray(abs_error, dtype=float)
    ok = np.isfinite(pred_std) & np.isfinite(abs_error) & (pred_std > 0)
    if ok.sum() < 20:
        return {"usable": False}

    s, e = pred_std[ok], abs_error[ok]
    rho = float(spearmanr(s, e).statistic)
    coverage = float((e <= 1.96 * s).mean())
    # Scale so that the 95% interval actually covers ~95%.
    scale = float(np.quantile(e / s, 0.95) / 1.96)

    order = np.argsort(s)
    n_bin = max(1, len(s) // 5)
    bins = []
    for i in range(0, len(s) - n_bin + 1, n_bin):
        sel = order[i:i + n_bin]
        bins.append({"mean_predicted_sd": round(float(s[sel].mean()), 3),
                     "observed_rmse": round(float(np.sqrt((e[sel] ** 2).mean())), 3),
                     "n": int(len(sel))})
    return {"usable": True, "spearman_sd_vs_error": round(rho, 3),
            "coverage_at_95": round(coverage, 3),
            "scale_for_honest_95": round(scale, 3),
            "by_predicted_sd_quintile": bins[:5]}


def predict_with_uncertainty(model, X) -> tuple[np.ndarray, np.ndarray]:
    """Prediction plus a per-molecule spread.

    For a forest this is the standard deviation across trees — free, and the
    cheapest honest signal that the model is out of its depth. Models without
    an ensemble return NaN rather than a fabricated confidence.
    """
    mean = np.asarray(model.predict(X), dtype=float)
    estimators = getattr(model, "estimators_", None)
    if not estimators:
        return mean, np.full_like(mean, np.nan)
    per_tree = np.stack([est.predict(X) for est in estimators])
    return mean, per_tree.std(axis=0)
