from __future__ import annotations

from collections.abc import Sequence

import numpy as np
from scipy.special import expit, logit
from sklearn.metrics import average_precision_score, roc_auc_score


def _clean(labels: Sequence[float], scores: Sequence[float]) -> tuple[np.ndarray, np.ndarray]:
    y, s = np.asarray(labels, float), np.asarray(scores, float)
    if y.ndim != 1 or s.ndim != 1 or len(y) != len(s):
        raise ValueError("Labels and scores must be aligned one-dimensional arrays")
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(s)):
        raise ValueError("Labels and scores must be finite; rows may not be silently dropped")
    if set(np.unique(y)) != {0, 1}:
        raise ValueError("Both binary outcome classes are required")
    return y.astype(int), s


def auc(labels: Sequence[float], scores: Sequence[float]) -> float:
    y, s = _clean(labels, scores)
    return float(roc_auc_score(y, s))


def average_precision(labels: Sequence[float], scores: Sequence[float]) -> float:
    y, s = _clean(labels, scores)
    return float(average_precision_score(y, s))


def bh_adjust(p_values: Sequence[float]) -> np.ndarray:
    p = np.asarray(p_values, float)
    adjusted = np.full_like(p, np.nan)
    finite = np.isfinite(p)
    values = p[finite]
    order = np.argsort(values)[::-1]
    ranked = values[order]
    corrected = np.minimum.accumulate(len(values) * ranked / np.arange(len(values), 0, -1))
    restored = np.empty_like(values)
    restored[order] = np.minimum(corrected, 1)
    adjusted[finite] = restored
    return adjusted


def _bootstrap_indices(labels: np.ndarray, n_boot: int, seed: int):
    cases, controls = np.flatnonzero(labels == 1), np.flatnonzero(labels == 0)
    rng = np.random.Generator(np.random.MT19937(seed))
    for _ in range(n_boot):
        yield np.r_[rng.choice(cases, len(cases), True), rng.choice(controls, len(controls), True)]


def stratified_bootstrap(labels, scores, n_boot=2_000, seed=20_260_825, return_boot=False):
    y, s = _clean(labels, scores)
    if n_boot < 2: raise ValueError("At least two bootstrap replicates are required")
    boot = np.asarray([(auc(y[i], s[i]), average_precision(y[i], s[i])) for i in _bootstrap_indices(y, n_boot, seed)])
    result = {
        "n": len(y), "n_case": int(y.sum()), "n_control": int((y == 0).sum()), "prevalence": float(y.mean()),
        "auroc": auc(y, s), "auroc_ci_low": float(np.quantile(boot[:, 0], .025)),
        "auroc_ci_high": float(np.quantile(boot[:, 0], .975)),
        "auroc_bootstrap_variance": float(np.var(boot[:, 0], ddof=1)),
        "logit_auroc_bootstrap_variance": float(np.var(logit(np.clip(boot[:, 0], 1e-6, 1 - 1e-6)), ddof=1)),
        "ap": average_precision(y, s), "ap_ci_low": float(np.quantile(boot[:, 1], .025)),
        "ap_ci_high": float(np.quantile(boot[:, 1], .975)),
        "ap_bootstrap_variance": float(np.var(boot[:, 1], ddof=1)),
    }
    return (result, boot) if return_boot else result


def paired_bootstrap(labels, score_a, score_b, n_boot=5_000, seed=20_260_825, return_boot=False):
    y, a = _clean(labels, score_a)
    y_b, b = _clean(labels, score_b)
    if n_boot < 2: raise ValueError("At least two bootstrap replicates are required")
    if not np.array_equal(y, y_b):
        raise ValueError("Paired scores do not share identical outcome rows")
    boot = np.asarray([
        (auc(y[i], a[i]) - auc(y[i], b[i]), average_precision(y[i], a[i]) - average_precision(y[i], b[i]))
        for i in _bootstrap_indices(y, n_boot, seed)
    ])

    def summarize(values, observed, name):
        lower = (np.sum(values <= 0) + 1) / (len(values) + 1)
        upper = (np.sum(values >= 0) + 1) / (len(values) + 1)
        return {
            f"{name}_difference": observed,
            f"{name}_difference_ci_low": float(np.quantile(values, .025)),
            f"{name}_difference_ci_high": float(np.quantile(values, .975)),
            f"{name}_bootstrap_variance": float(np.var(values, ddof=1)),
            f"{name}_paired_bootstrap_p": float(min(1, 2 * min(lower, upper))),
        }

    result = {
        **summarize(boot[:, 0], auc(y, a) - auc(y, b), "auroc"),
        **summarize(boot[:, 1], average_precision(y, a) - average_precision(y, b), "ap"),
    }
    return (result, boot) if return_boot else result


def dl_random_effects(effects, variances):
    y, variance = np.asarray(effects, float), np.maximum(np.asarray(variances, float), 1e-12)
    if len(y) != len(variance) or len(y) < 2 or not np.all(np.isfinite(y + variance)):
        raise ValueError("Random-effects inputs are invalid")
    weights = 1 / variance
    fixed = np.sum(weights * y) / np.sum(weights)
    q = float(np.sum(weights * (y - fixed) ** 2))
    df = len(y) - 1
    c_value = np.sum(weights) - np.sum(weights**2) / np.sum(weights)
    tau2 = float(max(0, (q - df) / c_value)) if c_value > 0 else 0.0
    random_weights = 1 / (variance + tau2)
    pooled = float(np.sum(random_weights * y) / np.sum(random_weights))
    se = float(np.sqrt(1 / np.sum(random_weights)))
    return {
        "n_cohorts": len(y), "pooled_effect": pooled, "pooled_se": se,
        "ci_low": pooled - 1.96 * se, "ci_high": pooled + 1.96 * se,
        "tau2": tau2, "q": q, "q_df": df,
        "i2_percent": float(max(0, (q - df) / q) * 100) if q > 0 else 0.0,
    }


def pool_auc(aurocs, logit_variances):
    transformed = logit(np.clip(np.asarray(aurocs, float), 1e-6, 1 - 1e-6))
    result = dl_random_effects(transformed, logit_variances)
    return {
        **result,
        "pooled_auroc": float(expit(result["pooled_effect"])),
        "pooled_auroc_ci_low": float(expit(result["ci_low"])),
        "pooled_auroc_ci_high": float(expit(result["ci_high"])),
    }
