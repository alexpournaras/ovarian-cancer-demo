"""Ridge-penalised Cox regression (Breslow ties) and concordance, in plain NumPy."""
import numpy as np


def fit_ridge_cox(X, time, event, alpha, iters=50, tol=1e-7):
    """Newton's method. `alpha` is the L2 penalty per sample (objective: mean NLL + alpha/2 |b|^2)."""
    order = np.argsort(-time, kind="stable")
    X, t, e = X[order], time[order], event[order].astype(float)
    n, p = X.shape
    last = np.searchsorted(-t, -t, side="right") - 1  # last index with the same time: whole risk set
    outer = X[:, :, None] * X[:, None, :]

    def nll(b):
        eta = X @ b
        logr = np.logaddexp.accumulate(eta)[last]
        return -(e * (eta - logr)).sum() / n + alpha / 2 * b @ b

    b = np.zeros(p)
    cur = nll(b)
    for _ in range(iters):
        eta = X @ b
        w = np.exp(eta - eta.max())
        s0 = np.cumsum(w)[last]
        s1 = np.cumsum(w[:, None] * X, 0)[last] / s0[:, None]
        s2 = np.cumsum(w[:, None, None] * outer, 0)[last] / s0[:, None, None]
        g = -(e[:, None] * (X - s1)).sum(0) / n + alpha * b
        H = (e[:, None, None] * (s2 - s1[:, :, None] * s1[:, None, :])).sum(0) / n + alpha * np.eye(p)
        step, lr = np.linalg.solve(H, g), 1.0
        while nll(b - lr * step) > cur + 1e-12 and lr > 1e-6:
            lr /= 2
        b = b - lr * step
        new = nll(b)
        if abs(cur - new) < tol:
            break
        cur = new
    return b


def cindex(time, event, risk):
    """Harrell's C: higher risk should mean shorter survival. NaN if no comparable pair."""
    comp = event.astype(bool)[:, None] & (
        (time[:, None] < time[None, :]) | ((time[:, None] == time[None, :]) & ~event.astype(bool)[None, :]))
    if not comp.any():
        return float("nan")
    d = risk[:, None] - risk[None, :]
    return float(((d > 0)[comp].sum() + 0.5 * (d == 0)[comp].sum()) / comp.sum())
