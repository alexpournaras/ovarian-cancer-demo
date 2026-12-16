"""One ridge-Cox model per data layer, fused by adding log-hazards. A missing layer contributes nothing."""
import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold
from cox import fit_ridge_cox, cindex

ALPHAS = [0.01, 0.03, 0.1, 0.3, 1.0, 3.0]
N_PC = {"rna": 20, "protein": 20}
N_GENES = 2000


class LayerModel:
    """Every step (gene selection, imputation, scaling, PCA, penalty) is learned on training patients only."""

    def __init__(self, layer, seed=0):
        self.layer, self.seed = layer, seed

    def _prep_fit(self, X):
        self.cols = X.columns
        if self.layer == "rna":
            self.cols = X.columns[np.argsort(-X.var().values)[:N_GENES]]
        A = X[self.cols].to_numpy(float)
        self.med = np.nanmedian(A, 0)
        A = np.where(np.isnan(A), self.med, A)
        self.mu, self.sd = A.mean(0), A.std(0)
        self.sd[self.sd == 0] = 1
        Z, self.V = (A - self.mu) / self.sd, None
        if self.layer in N_PC:
            _, sv, Vt = np.linalg.svd(Z, full_matrices=False)
            k = N_PC[self.layer]
            self.V = Vt[:k].T / (sv[:k] / np.sqrt(len(Z)))
        return self._prep(X)

    def _prep(self, X):
        A = X[self.cols].to_numpy(float)
        Z = (np.where(np.isnan(A), self.med, A) - self.mu) / self.sd
        return Z if self.V is None else Z @ self.V

    def fit(self, X, t, e):
        scores = np.zeros(len(ALPHAS))
        for tr, va in StratifiedKFold(5, shuffle=True, random_state=self.seed).split(X, e):
            Ztr = self._prep_fit(X.iloc[tr])
            Zva = self._prep(X.iloc[va])
            for i, a in enumerate(ALPHAS):
                # cross-validated partial likelihood of the held-out patients
                eta = Zva @ fit_ridge_cox(Ztr, t[tr], e[tr], a)
                o = np.argsort(-t[va])
                scores[i] += (e[va][o] * (eta[o] - np.logaddexp.accumulate(eta[o]))).sum()
        self.alpha = ALPHAS[int(scores.argmax())]
        self.b = fit_ridge_cox(self._prep_fit(X), t, e, self.alpha)
        return self

    def predict(self, X):
        return self._prep(X) @ self.b

    def weights(self):
        """Log-hazard per 1 SD of each original feature."""
        return pd.Series(self.b if self.V is None else self.V @ self.b, index=self.cols)


def out_of_fold(c, layers, splits, seed=0):
    """Log-hazard per patient and layer, always from models that never saw that patient."""
    out = pd.DataFrame(np.nan, index=c.index, columns=list(layers))
    for tr, te in splits:
        tr, te = c.index[tr], c.index[te]
        for k, X in layers.items():
            a, b = X.index.intersection(tr), X.index.intersection(te)
            if len(b):
                m = LayerModel(k, seed).fit(X.loc[a], c.time[a].to_numpy(), c.event[a].to_numpy())
                out.loc[b, k] = m.predict(X.loc[b])
    return out


def fuse(oof, use):
    """Sum of the available log-hazards; NaN only if the patient has none of the chosen layers."""
    return oof[list(use)].sum(axis=1, min_count=1)


def bootstrap_ci(t, e, r, n=1000, seed=0):
    rng = np.random.default_rng(seed)
    v = [cindex(t[i], e[i], r[i]) for i in (rng.integers(0, len(t), len(t)) for _ in range(n))]
    return [float(x) for x in np.nanpercentile(v, [2.5, 97.5])]
