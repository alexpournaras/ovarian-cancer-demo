import sys
from pathlib import Path
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cox import fit_ridge_cox, cindex
from model import LayerModel, fuse
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index


def sim(n=300, p=4, seed=1):
    rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, p)); X = (X - X.mean(0)) / X.std(0)
    t = rng.exponential(np.exp(-X @ np.array([.8, -.5, 0, 0])[:p])); c = rng.exponential(1.5, n)
    return X, np.minimum(t, c), (t <= c).astype(float)


def test_matches_lifelines():
    X, t, e = sim()
    ours = fit_ridge_cox(X, t, e, 0.1)
    d = pd.DataFrame(X).assign(t=t, e=e)
    theirs = CoxPHFitter(penalizer=0.1).fit(d, "t", "e").params_.to_numpy()
    assert np.allclose(ours, theirs, atol=1e-2)


def test_cindex_matches_lifelines():
    X, t, e = sim()
    t = np.round(t, 1) + .1
    r = np.round(X[:, 0], 1)
    assert abs(cindex(t, e, r) - concordance_index(t, -r, e)) < 1e-9


def test_pure_noise_is_not_predictive():
    rng = np.random.default_rng(0); cs = []
    for s in range(6):
        _, t, e = sim(seed=s)
        X = pd.DataFrame(rng.normal(size=(300, 100)))
        m = LayerModel("protein").fit(X[:200], t[:200], e[:200])
        cs.append(cindex(t[200:], e[200:], m.predict(X[200:])))
    assert abs(np.mean(cs) - .5) < .06


def test_fusion_skips_missing_layers():
    o = pd.DataFrame({"a": [1., np.nan, np.nan], "b": [2., 3., np.nan]})
    f = fuse(o, ["a", "b"])
    assert f[0] == 3 and f[1] == 3 and np.isnan(f[2])
