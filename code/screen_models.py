"""Count models and top-mileage scoring used in the screening experiment."""
import numpy as np, pandas as pd, xgboost as xgb
from scipy.optimize import minimize
from scipy.special import gammaln, digamma, xlogy

def features(d):
    x = pd.DataFrame(index=d.index)
    x["log_AADT"] = np.log(d.ADT_CUR / 10000)
    for c in ["TRK_AADT_PCT", "NUM_LANES", "LANE_WIDTH", "S_WID_O", "SPD_MAX"]:
        x[c] = d[c]
    x["turn"] = np.log1p(d.bend)
    x["divided"] = (d.MED_TYPE > 0).astype(float)
    x["urban"] = (d.RU != 1).astype(float)
    x["freeway"] = d.F_SYSTEM.isin([1, 2]).astype(float)
    x["arterial"] = d.F_SYSTEM.isin([3, 4]).astype(float)
    return x

def nb_fit(X, y, off):
    """NB2 maximum likelihood with analytic gradient; Poisson start."""
    Z = np.column_stack([np.ones(len(X)), X])
    def pois(b):
        mu = np.exp(np.clip(Z @ b + off, -30, 10))
        return (mu - y * (Z @ b)).sum(), Z.T @ (mu - y)
    b0 = np.zeros(Z.shape[1]); b0[0] = np.log(y.sum() / np.exp(off).sum())
    b0 = minimize(pois, b0, jac=True, method="L-BFGS-B", options=dict(maxiter=2000)).x
    def nb(p):
        b, a = p[:-1], np.exp(p[-1]); r = 1 / a
        mu = np.exp(np.clip(Z @ b + off, -30, 10))
        ll = gammaln(y + r) - gammaln(r) + r * np.log(r / (r + mu)) + xlogy(y, mu / (r + mu))
        gb = Z.T @ ((mu - y) / (1 + a * mu))
        dr = digamma(y + r) - digamma(r) + np.log(r / (r + mu)) + 1 - (r + y) / (r + mu)
        return -ll.sum(), np.r_[gb, dr.sum() * r]
    res = minimize(nb, np.r_[b0, np.log(0.5)], jac=True, method="L-BFGS-B",
                   bounds=[(None, None)] * Z.shape[1] + [(-9, 4)], options=dict(maxiter=3000, ftol=1e-12))
    return res.x[:-1], np.exp(res.x[-1]), res.success

def boost(x, y, wt, pars, seed=417):
    a = xgb.DMatrix(x, label=y / wt, weight=wt, nthread=2)
    return xgb.train(dict(objective="count:poisson", max_depth=pars[0], eta=0.08, reg_lambda=3,
        min_child_weight=8, nthread=2, tree_method="hist", seed=seed, base_score=float(y.sum() / wt.sum())),
        a, num_boost_round=pars[1])

def fit(d, x, y, n, pars, tree_only=False):
    """Annual expected counts per window. y: total count over n training years."""
    L = d.length.values; out = {}
    r = boost(x, y, n * L, pars).predict(xgb.DMatrix(x)) * L
    out["XGB"] = r
    if tree_only:
        return pd.DataFrame(out, index=d.index), np.nan, True
    out["AADT"] = d.ADT_CUR.values * L * (y.sum() / (d.ADT_CUR.values * L).sum() / n)
    out["History"] = y / n
    z = ((x - x.mean()) / x.std()).values
    b, a, ok = nb_fit(z, y, np.log(n * L))
    mu = np.exp(np.column_stack([np.ones(len(z)), z]) @ b) * L
    out["NB"] = mu
    out["EB"] = mu * (1 + a * y) / (1 + a * n * mu)
    out["XGB_EB"] = r * (1 + a * y) / (1 + a * n * r)
    return pd.DataFrame(out, index=d.index), a, ok

def pick(d, mu, keep, budget=0.05):
    """Boolean mask of highest predicted count per mile within a mileage budget."""
    i = np.flatnonzero(keep); L = d.length.values[i]
    o = i[np.lexsort((d.tie.values[i], -(np.asarray(mu)[i] / L)))]
    j = np.searchsorted(np.cumsum(d.length.values[o]), budget * L.sum()) + 1
    m = np.zeros(len(d), bool); m[o[:j]] = True
    return m

def deviance(y, mu):
    return 2 * (xlogy(y, y / mu) - y + mu)
