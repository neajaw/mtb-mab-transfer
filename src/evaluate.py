"""Metrics, confidence intervals and campaign-stratified evaluation."""

from __future__ import annotations

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    matthews_corrcoef,
    roc_auc_score,
)


#: Every :func:`evaluate` call appends its metrics here, so a run can export a
#: tidy table of results without recomputing anything. Clear it with
#: ``RECORDS.clear()`` when re-running cells.
RECORDS: list[dict] = []


def make_model(seed: int = 0) -> RandomForestClassifier:
    return RandomForestClassifier(
        n_estimators=300, n_jobs=-1, random_state=seed, class_weight="balanced"
    )


def evaluate(X_train, y_train, X_test, y_test, name: str):
    """Fit and report four metrics together.

    AUC alone overstates performance on imbalanced sets. MCC and balanced accuracy
    are computed at a fixed 0.5 threshold and therefore degrade when prevalence
    shifts between training and test, even if ranking is unaffected - compare
    AUPRC against the prevalence floor rather than against another dataset's AUPRC.
    """
    model = make_model().fit(X_train, y_train)
    proba = model.predict_proba(X_test)[:, 1]
    pred = (proba >= 0.5).astype(int)
    row = {
        "split": name.strip(),
        "auc": round(float(roc_auc_score(y_test, proba)), 3),
        "auprc": round(float(average_precision_score(y_test, proba)), 3),
        "mcc": round(float(matthews_corrcoef(y_test, pred)), 3),
        "balanced_accuracy": round(float(balanced_accuracy_score(y_test, pred)), 3),
        "n_test": int(len(y_test)),
        "active_fraction": round(float(y_test.mean()), 3),
    }
    RECORDS.append(row)
    print(
        f"{name}  AUC {row['auc']:.3f} | AUPRC {row['auprc']:.3f} | "
        f"MCC {row['mcc']:.3f} | BA {row['balanced_accuracy']:.3f} | "
        f"n={row['n_test']}, {y_test.mean():.0%} active"
    )
    return model


def boot_auc(y, proba, n: int = 2000, seed: int = 0) -> np.ndarray:
    """Percentile bootstrap confidence interval for AUC."""
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        idx = rng.integers(0, len(y), len(y))
        if 0 < y[idx].mean() < 1:
            out.append(roc_auc_score(y[idx], proba[idx]))
    return np.percentile(out, [2.5, 97.5]).round(3)


def similarity_bands(y, proba, sims, edges=(0, 0.3, 0.4, 0.6, 1.01)) -> pd.DataFrame:
    """Performance as a function of distance from the training set."""
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (sims >= lo) & (sims < hi)
        if sel.sum() > 20 and 0 < y[sel].mean() < 1:
            rows.append(
                {
                    "band": f"{lo}-{hi}",
                    "n": int(sel.sum()),
                    "frac_active": round(float(y[sel].mean()), 3),
                    "auc": round(float(roc_auc_score(y[sel], proba[sel])), 3),
                    "ci": boot_auc(y[sel], proba[sel]).tolist(),
                }
            )
    return pd.DataFrame(rows)


def stratified_auc(y, proba, groups) -> tuple[float, int]:
    """AUC counting concordant pairs only within groups.

    Pooled AUC across screening campaigns with different hit rates can reward a
    model for telling campaigns apart rather than ranking compounds. Comparing
    each active only against inactives from the same source document removes that
    contribution, and uses far more pairs than per-campaign AUCs computed
    separately.
    """
    num = den = 0.0
    for g in pd.Series(groups).dropna().unique():
        sel = (groups == g).values if hasattr(groups, "values") else (groups == g)
        yy, pp = y[sel], proba[sel]
        pos, neg = pp[yy == 1], pp[yy == 0]
        if len(pos) and len(neg):
            num += (pos[:, None] > neg[None, :]).sum()
            num += 0.5 * (pos[:, None] == neg[None, :]).sum()
            den += len(pos) * len(neg)
    return (num / den if den else float("nan")), int(den)


def boot_stratified_auc(y, proba, groups, n: int = 2000, seed: int = 0) -> np.ndarray:
    """Cluster bootstrap over groups - pairs within a group are not independent."""
    uniq = pd.Series(groups).dropna().unique()
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n):
        num = den = 0.0
        for g in rng.choice(uniq, len(uniq), replace=True):
            sel = (groups == g).values if hasattr(groups, "values") else (groups == g)
            yy, pp = y[sel], proba[sel]
            pos, neg = pp[yy == 1], pp[yy == 0]
            if len(pos) and len(neg):
                num += (pos[:, None] > neg[None, :]).sum()
                num += 0.5 * (pos[:, None] == neg[None, :]).sum()
                den += len(pos) * len(neg)
        if den:
            out.append(num / den)
    return np.percentile(out, [2.5, 97.5]).round(3)
