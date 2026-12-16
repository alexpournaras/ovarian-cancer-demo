"""Second demo: benign or malignant ovarian tumour from blood tests, and why the obvious model is misleading.

The data must be downloaded by hand (the host blocks scripts): https://data.mendeley.com/datasets/th7fztbrv9/11
Put the five .xlsx files in data/raw/soochow, then run: python src/triage.py  ->  docs/triage.json
"""
from pathlib import Path
import json
import warnings
import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegressionCV
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "soochow"
MARKERS = ["CA125", "HE4", "CEA", "CA19-9", "AFP"]
COUNT = ["MPV", "BASO#", "BASO%", "EO#", "EO%", "MCH", "RDW", "PDW", "HGB", "LYM#", "LYM%", "MONO#", "MONO%", "PLT",
         "NEU", "RBC", "PCT", "HCT", "MCV"]
SMALL = ["Age", "Menopause", "CA125", "HE4"]  # the inputs of ROMA plus age, chosen before fitting
LOG = MARKERS + ["CA72-4"]


def load():
    d = pd.read_excel(RAW / "Supplementary data 1.xlsx").set_index("SUBJECT_ID")
    for c in d.columns[d.dtypes == object]:  # values such as ">5000.00" are set to the detection limit
        d[c] = pd.to_numeric(d[c].astype(str).str.strip().str.lstrip("<>"), errors="coerce")
    group2 = pd.read_excel(RAW / "Supplementary data 5.xlsx").SUBJECT_ID
    y = (d.pop("TYPE") == 0).astype(int)  # in the source file 0 = cancer, 1 = benign
    d[LOG] = np.log(d[LOG])
    return d, y, pd.Series(d.index.isin(group2), d.index)


def roma(d):
    """Risk of Ovarian Malignancy Algorithm, published coefficients, as a percentage. Markers are already logged."""
    pi = np.where(d.Menopause == 1, -8.09 + 1.04 * d.HE4 + 0.732 * d.CA125, -12.0 + 2.38 * d.HE4 + 0.0626 * d.CA125)
    return pd.Series(100 / (1 + np.exp(-pi)), d.index)


def logistic():
    return make_pipeline(SimpleImputer(strategy="median"), StandardScaler(),
                         LogisticRegressionCV(Cs=np.logspace(-3, 1, 9), cv=StratifiedKFold(5, shuffle=True, random_state=0),
                                              scoring="neg_log_loss", max_iter=2000))


def trees():
    return HistGradientBoostingClassifier(max_iter=150, learning_rate=.05, max_leaf_nodes=7, min_samples_leaf=10, random_state=0)


def cv_scores(make, X, y, repeats=10):
    s = np.zeros(len(y))
    for tr, te in RepeatedStratifiedKFold(n_splits=5, n_repeats=repeats, random_state=0).split(X, y):
        s[te] += make().fit(X.iloc[tr], y.iloc[tr]).predict_proba(X.iloc[te])[:, 1] / repeats
    return pd.Series(s, y.index)


def auc(y, s, n=2000):
    """AUC with a bootstrap interval, resampling cancers and benign tumours separately."""
    rng, p, q = np.random.default_rng(0), s[y == 1].to_numpy(), s[y == 0].to_numpy()
    m = (p[:, None] > q) + .5 * (p[:, None] == q)
    b = [m[np.ix_(rng.integers(0, len(p), len(p)), rng.integers(0, len(q), len(q)))].mean() for _ in range(n)]
    return {"auc": float(m.mean()), "ci": [float(v) for v in np.percentile(b, [2.5, 97.5])], "pos": len(p), "neg": len(q)}


def paired(y, a, b, n=2000):
    rng, P, Q = np.random.default_rng(0), np.where(y == 1)[0], np.where(y == 0)[0]
    a, b, y = a.to_numpy(), b.to_numpy(), y.to_numpy()
    f = lambda i: roc_auc_score(y[i], a[i]) - roc_auc_score(y[i], b[i])
    d = [f(np.r_[rng.choice(P, len(P)), rng.choice(Q, len(Q))]) for _ in range(n)]
    return {"delta": float(f(np.r_[P, Q])), "ci": [float(v) for v in np.percentile(d, [2.5, 97.5])]}


def main():
    warnings.filterwarnings("ignore")
    X, y, group2 = load()
    other = [c for c in X if c not in COUNT + MARKERS + ["CA72-4", "Age", "Menopause"]]
    ok = X.CA125.notna() & X.HE4.notna()  # every model is compared on the same patients, those ROMA can score
    models = {"roma": None, "ca125": None, "small": (logistic, SMALL), "all_linear": (logistic, list(X)), "all_trees": (trees, list(X))}
    fixed = {"roma": roma(X), "ca125": X.CA125}
    res, cv = {"n": int(ok.sum()), "cancer": int(y[ok].sum()), "total": len(y), "models": {}}, {}
    for k, m in models.items():
        A, B = ok & ~group2, ok & group2
        if m is None:
            cv[k] = fixed[k][ok]; fwd = fixed[k][B]; back = fixed[k][A]
        else:
            make, cols = m
            cv[k] = cv_scores(make, X.loc[ok, cols], y[ok])
            fwd = pd.Series(make().fit(X.loc[A, cols], y[A]).predict_proba(X.loc[B, cols])[:, 1], X.index[B])
            back = pd.Series(make().fit(X.loc[B, cols], y[B]).predict_proba(X.loc[A, cols])[:, 1], X.index[A])
        res["models"][k] = {"cv": auc(y[ok], cv[k]), "g1_to_g2": auc(y[B], fwd), "g2_to_g1": auc(y[A], back)}
    res["small_vs_roma"] = paired(y[ok], cv["small"], cv["roma"])
    res["all_vs_small"] = paired(y[ok], cv["all_trees"], cv["small"])

    # Both groups below are benign, so a fair blood test should not be able to tell them apart (AUC 0.5).
    ben = y == 0
    res["batch"] = {k: auc(group2[ben].astype(int), cv_scores(trees, X.loc[ben, c], group2[ben].astype(int)))
                    for k, c in {"small": SMALL, "chemistry": other, "count": [c for c in COUNT if c != "NEU"]}.items()}
    miss = X.NEU.isna()
    res["neu_missing"] = {"n": int(miss.sum()), "benign": int((miss & ben).sum())}

    r, post = cv["roma"], X.Menopause[ok] == 1
    flag = np.where(post, r >= 29.9, r >= 11.4)
    yy = y[ok]
    sens, spec = flag[yy == 1].mean(), 1 - flag[yy == 0].mean()
    cut = np.quantile(cv["small"][yy == 0], spec)
    res["operating"] = {"roma_sens": float(sens), "roma_spec": float(spec), "small_sens": float((cv["small"][yy == 1] > cut).mean())}

    final = logistic().fit(X.loc[ok, SMALL], yy)
    sc, lr = final[1], final[2]
    w = lr.coef_[0] / sc.scale_
    res["formula"] = {"intercept": float(lr.intercept_[0] - (w * sc.mean_).sum()), **{k: float(v) for k, v in zip(SMALL, w)}}
    res["patients"] = [[int(y[i]), int(X.Menopause[i]), int(X.Age[i]), round(float(np.exp(X.CA125[i])), 1), round(float(np.exp(X.HE4[i])), 1),
                        round(float(cv["small"][i]), 4), round(float(r[i]), 1), int(group2[i])] for i in X.index[ok]]
    (ROOT / "docs" / "triage.json").write_text(json.dumps(res, separators=(",", ":")))
    show = {k: v for k, v in res.items() if k != "patients"}
    (ROOT / "results" / "triage.json").write_text(json.dumps(show, indent=1))
    for k, v in res["models"].items():
        print(f"{k:11s}", *(f"{n} {a['auc']:.3f} [{a['ci'][0]:.3f},{a['ci'][1]:.3f}] {a['pos']}/{a['neg']} " for n, a in v.items()))
    for k in ("small_vs_roma", "all_vs_small", "batch", "neu_missing", "operating", "formula"):
        print(k, res[k])
    chk = final.predict_proba(X.loc[ok, SMALL])[:, 1]
    mine = 1 / (1 + np.exp(-(res["formula"]["intercept"] + X.loc[ok, SMALL].to_numpy() @ w)))
    assert np.allclose(chk, mine)


if __name__ == "__main__":
    main()
