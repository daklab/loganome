"""Ornstein-Uhlenbeck and Brownian-motion models of a trait on an ultrametric species tree, with measurement error.

Tree: an ultrametric tree is fully described by the pairwise divergence times t_ij (My) and its height H; the shared path
from the root of tips i and j is H - t_ij.
OU with the root at the optimum theta (Hansen 1997; fixed-root parametrization, nests BM as alpha -> 0):
    Cov(y_i, y_j) = v (exp(-2 alpha t_ij) - exp(-2 alpha H)),  v = sigma^2 / (2 alpha),
    E y_i = theta (+ Delta (1 - exp(-alpha a_c)) for tips in a clade whose optimum shifted a_c My ago on its stem).
BM: Cov(y_i, y_j) = sigma^2 (H - t_ij), E y_i = theta (+ Delta for clade tips).
Observed tips add diag(s_i^2 + tau^2): s_i^2 known sampling variance of the species mean, tau^2 estimated extra variance
(within-species variation not captured by s_i^2, technical noise). theta and Delta are profiled out by GLS.
Half-life ln(2) / alpha; phylogenetic share of variance v (1 - exp(-2 alpha H)) / (that + mean(s^2) + tau^2).
"""
import numpy as np
from scipy.optimize import minimize

LN2 = np.log(2.0)


def divergence_matrix(species, times):
    """species: list; times: dict (a, b) -> My (both orders). Returns t (n x n) and H."""
    n = len(species)
    t = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            t[i, j] = t[j, i] = times[(species[i], species[j])]
    return t, t.max()


def stem_age(species, clade, times):
    """age of the clade's stem: smallest divergence between a member and a non-member."""
    inn = [s for s in species if s in clade]
    out = [s for s in species if s not in clade]
    return min(times[(a, b)] for a in inn for b in out)


def _cov(model, p, t, H):
    if model == "bm":
        return np.exp(p[0]) * (H - t)
    a, v = np.exp(p[0]), np.exp(p[1])
    return v * (np.exp(-2 * a * t) - np.exp(-2 * a * H))


def _nll(p, model, y, t, H, s2, X, shift_age):
    k = 1 if model == "bm" else 2
    C = _cov(model, p, t, H) + np.diag(s2 + np.exp(p[k]))
    try:
        L = np.linalg.cholesky(C)
    except np.linalg.LinAlgError:
        return 1e10
    Xm = X.copy()
    if X.shape[1] > 1 and model == "ou":  # shifted optimum is approached at rate alpha since the stem
        Xm[:, 1] = X[:, 1] * (1 - np.exp(-np.exp(p[0]) * shift_age))
    Ly = np.linalg.solve(L, y)
    if Xm.shape[1] == 0:  # optimum fixed at 0
        r = Ly
    else:
        LX = np.linalg.solve(L, Xm)
        beta, *_ = np.linalg.lstsq(LX, Ly, rcond=None)
        r = Ly - LX @ beta
    return 0.5 * (r @ r) + np.log(np.diag(L)).sum() + 0.5 * len(y) * np.log(2 * np.pi)


def fit(y, t, H, s2=None, model="ou", clade=None, shift_age=0.0, hl_bounds=(0.5, None), theta0=False):
    """Fit one trait. y: tip values (n,); t: divergence matrix (n x n) of these tips; s2: known variances or None;
    clade: boolean (n,) for an optimum shift; theta0: optimum (and root) fixed at 0. Returns dict with loglik, parameters,
    half-life, phylogenetic share and, unless theta0, the GLS optimum theta with its standard error."""
    n = len(y)
    s2 = np.zeros(n) if s2 is None else np.asarray(s2, float)
    if theta0:
        X = np.zeros((n, 0))
    else:
        X = np.ones((n, 1)) if clade is None else np.column_stack([np.ones(n), clade.astype(float)])
    var = max(np.var(y), 1e-6)
    hl_hi = hl_bounds[1] or 10 * H
    a_lo, a_hi = LN2 / hl_hi, LN2 / hl_bounds[0]
    best = None
    if model == "bm":
        starts = [[np.log(var / H), np.log(var * f)] for f in (0.1, 0.5)]
        bounds = [(np.log(var / H) - 12, np.log(var / H) + 6), (np.log(var) - 14, np.log(var) + 3)]
    else:
        starts = [[np.log(LN2 / hl), np.log(var), np.log(var * f)] for hl in (5.0, 50.0, 500.0) for f in (0.1, 0.5)]
        bounds = [(np.log(a_lo), np.log(a_hi)), (np.log(var) - 8, np.log(var) + 8), (np.log(var) - 14, np.log(var) + 3)]
    for x0 in starts:
        r = minimize(_nll, x0, args=(model, y, t, H, s2, X, shift_age), method="L-BFGS-B", bounds=bounds)
        if best is None or r.fun < best.fun:
            best = r
    p = best.x
    out = {"loglik": -best.fun, "n": n, "tau2": float(np.exp(p[-1]))}
    if model == "bm":
        out["sigma2"] = float(np.exp(p[0]))
        phy = out["sigma2"] * H
    else:
        a, v = np.exp(p[0]), np.exp(p[1])
        out.update(alpha=float(a), v=float(v), sigma2=float(2 * a * v), half_life=float(LN2 / a))
        phy = v * (1 - np.exp(-2 * a * H))
    out["phylo_share"] = float(phy / (phy + s2.mean() + out["tau2"]))
    if not theta0 and clade is None:
        C = _cov(model, p, t, H) + np.diag(s2 + np.exp(p[-1]))
        Ci1 = np.linalg.solve(C, np.ones(n))
        out["theta"] = float(Ci1 @ y / Ci1.sum())
        out["theta_se"] = float(1 / np.sqrt(Ci1.sum()))
    if clade is not None:  # report the GLS shift estimate
        C = _cov(model, p, t, H) + np.diag(s2 + np.exp(p[-1]))
        Xm = X.copy()
        if model == "ou":
            Xm[:, 1] *= 1 - np.exp(-np.exp(p[0]) * shift_age)
        Ci = np.linalg.inv(C)
        beta = np.linalg.solve(Xm.T @ Ci @ Xm, Xm.T @ Ci @ y)
        out["delta"] = float(beta[1])  # shift of the optimum
        out["delta_tip"] = float(beta[1] * (np.mean(Xm[clade, 1]) if model == "ou" else 1.0))  # shift expected at the clade tips
    return out


# ---- empirical Bayes over the OU rate: profile likelihoods on a half-life grid, shared prior, integrated test
HL_GRID = np.array([2.0, 5.0, 10.0, 20.0, 35.0, 60.0, 100.0, 170.0, 300.0, 500.0, 1000.0, 4351.0])


def profile_grid(y, t, H, s2=None, hls=HL_GRID, theta0=False):
    """Profile log-likelihood at each half-life in hls, maximizing over log v and log tau^2 (optimum theta by GLS, or 0).
    Returns ll, v, tau2 arrays (len(hls),). Optimizations are warm-started along the grid."""
    n = len(y)
    s2 = np.zeros(n) if s2 is None else np.asarray(s2, float)
    X = np.zeros((n, 0)) if theta0 else np.ones((n, 1))
    var = max(np.var(y) + (np.mean(y) ** 2 if theta0 else 0), 1e-6)
    bounds = [(np.log(var) - 8, np.log(var) + 8), (np.log(var) - 14, np.log(var) + 3)]
    ll, vv, tt = np.empty(len(hls)), np.empty(len(hls)), np.empty(len(hls))
    x0s = [np.array([np.log(var), np.log(var * 0.1)]), np.array([np.log(var * 0.1), np.log(var * 0.5)])]
    prev = None
    for k, hl in enumerate(hls):
        la = np.log(LN2 / hl)
        f = lambda q: _nll(np.array([la, q[0], q[1]]), "ou", y, t, H, s2, X, 0.0)
        best = None
        for x0 in ([prev] if prev is not None else []) + x0s:
            r = minimize(f, x0, method="L-BFGS-B", bounds=bounds)
            if best is None or r.fun < best.fun:
                best = r
        prev = best.x
        ll[k], vv[k], tt[k] = -best.fun, np.exp(best.x[0]), np.exp(best.x[1])
    return ll, vv, tt


def eb_prior(LL: np.ndarray, iters: int = 500, tol: float = 1e-8) -> np.ndarray:
    """Nonparametric ML prior over the grid by EM. LL: traits x grid log-likelihoods. Returns weights (grid,)."""
    K = LL.shape[1]
    w = np.full(K, 1.0 / K)
    L = np.exp(LL - LL.max(1, keepdims=True))
    for _ in range(iters):
        P = L * w
        P /= P.sum(1, keepdims=True)
        w_new = P.mean(0)
        if np.abs(w_new - w).max() < tol:
            w = w_new
            break
        w = w_new
    return w


def integrated_stat(LL1: np.ndarray, LL0: np.ndarray, w: np.ndarray) -> np.ndarray:
    """2 log of the ratio of prior-integrated likelihoods (theta free vs theta = 0), per trait."""
    lw = np.log(np.maximum(w, 1e-300))
    def lse(A):
        m = A.max(1, keepdims=True)
        return (m + np.log(np.exp(A - m).sum(1, keepdims=True)))[:, 0]
    return 2 * (lse(np.atleast_2d(LL1) + lw) - lse(np.atleast_2d(LL0) + lw))


def simulate(t, H, s2, hl, v, tau2, rng, theta=0.0):
    """One draw of tip values under fixed-root OU with optimum theta plus measurement noise."""
    a = LN2 / hl
    C = v * (np.exp(-2 * a * t) - np.exp(-2 * a * H)) + np.diag(np.asarray(s2) + tau2)
    return theta + np.linalg.cholesky(C + 1e-12 * np.eye(len(s2))) @ rng.standard_normal(len(s2))


R_GRID = np.array([0.01, 0.05, 0.2, 0.5, 1.0, 2.0, 5.0])


def profile_grid2(y, t, H, s2=None, hls=HL_GRID, rs=R_GRID, theta0=False):
    """Profile log-likelihood on a (half-life x noise ratio r = tau^2 / v) grid, maximizing only over the scale v (theta by GLS
    or 0). Returns ll (len(hls) * len(rs),) in half-life-major order and v of the same shape."""
    from scipy.optimize import minimize_scalar
    n = len(y)
    s2 = np.zeros(n) if s2 is None else np.asarray(s2, float)
    X = np.zeros((n, 0)) if theta0 else np.ones((n, 1))
    var = max(np.var(y) + (np.mean(y) ** 2 if theta0 else 0), 1e-6)
    ll, vv = [], []
    for hl in hls:
        la = np.log(LN2 / hl)
        for r in rs:
            f = lambda lv: _nll(np.array([la, lv, lv + np.log(r)]), "ou", y, t, H, s2, X, 0.0)
            o = minimize_scalar(f, bounds=(np.log(var) - 10, np.log(var) + 6), method="bounded", options={"xatol": 1e-3})
            ll.append(-o.fun); vv.append(np.exp(o.x))
    return np.array(ll), np.array(vv)
