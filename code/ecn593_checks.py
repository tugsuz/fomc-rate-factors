"""How many factors move interest rates at FOMC announcements? Applied project for ECN 593 (December 2026).
Ahn and Perez (2010) against the Cragg and Donald test of the rates literature, on rate changes around FOMC announcements.

Run from code/:
    python3 ecn593_checks.py panel      step 2: Swanson's panel from USMPD, and how close USMPD is to his data
    python3 ecn593_checks.py cd         step 3: the test of the literature (Gurkaynak, Sack and Swanson 2005; Swanson 2021)
    python3 ecn593_checks.py search     step 3, addition: how many starting points reach the minimum of that test
    python3 ecn593_checks.py ap         step 4: Ahn and Perez (2010) on the same data
    python3 ecn593_checks.py series     step 5: both methods against the number of series
    python3 ecn593_checks.py sim        step 6: artificial panels with a known number of factors (about 20 minutes on two cores)
    python3 ecn593_checks.py splits     addition: the 70 splits of step 4 on artificial panels
    python3 ecn593_checks.py figure     the figure of step 5 in plain matplotlib, saved as fig_number_of_series_plain.png
                                        (fig_number_of_series.png was drawn with the same code and a style sheet)
Results: results/ecn593_2026-12-06/, one text file and one csv for each step.
Needs numpy, pandas, scipy, openpyxl, and matplotlib for the figure.

Data: data_public/fed/USMPD.xlsx (sheet Statements) and Swanson's spreadsheet
data_public/swanson/pre-and-post-ZLB-factors-extended.xlsx (the dates and the three estimated factors of Swanson 2021).
Both are public. The script code/download_public_data.sh fetches them.

Notation: m = number of all factors of one panel. r = number of factors of one group of series that are correlated with
another group (the rank of the cross-covariance matrix of the two groups).
m0 and r0 are the values under test. The rates papers write k0 for m0. k is never a number of factors in this file.

The functions std, scaled, mode, shares, gmm_j, select, count_m, count_r, cancorr, pcs, cd_rank, cd_sequence, pick, anderson
and cd_factor are copies without change from the code of the term paper that this project continues
(github.com/tugsuz/fomc-factor-structure: review_checks.py, ap_tools_v2.py and paper_checks.py), so that this file runs alone.
The code also computes a version in which each event is scaled. The paper does not use it.
"""
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("ECN593_ROOT", os.path.dirname(HERE))
USMPD = os.path.join(ROOT, "data_public", "fed", "USMPD.xlsx")
SWANSON = os.environ.get("ECN593_SWANSON", os.path.join(ROOT, "data_public", "swanson", "pre-and-post-ZLB-factors-extended.xlsx"))
OUT = os.environ.get("ECN593_OUT", os.path.join(ROOT, "results", "ecn593_2026-12-06"))

CRIT = ["seq", "bic1", "bic2", "bic3"]
FUT5 = ["MP1", "MP2", "ED2", "ED3", "ED4"]                      # Gurkaynak, Sack and Swanson (2005)
UST3 = ["UST2Y", "UST5Y", "UST10Y"]
S8 = FUT5 + UST3                                                # Swanson (2021)
UST5 = ["UST3M", "UST2Y", "UST5Y", "UST10Y", "UST30Y"]
UST6 = ["UST3M", "UST6M", "UST2Y", "UST5Y", "UST10Y", "UST30Y"]
SIM_COLS = FUT5 + UST5                                          # the ten series of the artificial panels
IDX8 = [0, 1, 2, 3, 4, 6, 7, 8]                                 # Swanson's eight series inside SIM_COLS
# Table 2 of Swanson (2021): Wald statistic, degrees of freedom, P value for m0 = 0, 1, 2, 3 (241 announcements, 1991 to 2019)
SWANSON_T2 = [(0, 92.8, 28, 7.2e-9), (1, 56.8, 20, 0.00002), (2, 28.5, 13, 0.008), (3, 11.7, 7, 0.111)]
# nested sets for step 5: the series that is added at each N (my pick; N = 5 is the set of GSS 2005, N = 8 the set of Swanson 2021)
ADD = ["UST2Y", "UST10Y", "UST5Y", "UST30Y", "ED6", "UST3M", "ED8", "ED1", "ED5", "FF4", "ED7"]
FUT_ADD = ["ED6", "ED8", "ED1", "ED5", "FF4", "ED7"]            # futures added to the five of GSS in the two-market version


def write(name, lines):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def fmt(v, n=None, d=3):
    v = list(v)[:n] if n else list(v)
    return " ".join(f"{x:.{d}f}" for x in v)


# ------------------------------------------------------------------ copies without change (review_checks.py)
def std(X):
    return (X - X.mean(0)) / X.std(0, ddof=1)


def scaled(X):
    Z = std(X)
    return Z / np.sqrt((Z ** 2).mean(1, keepdims=True))


def shares(v):
    v = np.asarray(v, float)
    vals, cnt = np.unique(v[~np.isnan(v)], return_counts=True)
    order = np.argsort(-cnt)
    return ", ".join(f"{int(vals[i])}: {cnt[i] / cnt.sum():.2f}" for i in order[:4])


def mode(v):
    vals, cnt = np.unique(v[~np.isnan(v)], return_counts=True)
    return vals[np.argmax(cnt)]


# ------------------------------------------------------------------ copies without change (ap_tools_v2.py)
def gmm_j(Y2, Y1, Z, L=0, centered=False):
    """Two-step GMM J test of E[z (y2 - a - B'y1)] = 0. Returns J, degrees of freedom and the number of moments.
    L is the Newey and West bandwidth here (0 = White)."""
    T = len(Z)
    Z = Z - Z.mean(0)
    Y2 = Y2 - Y2.mean(0)
    n2, q = Y2.shape[1], Z.shape[1]
    c = 0 if Y1 is None else Y1.shape[1]
    if n2 * q > T / 2:
        return np.nan, n2 * (q - c)
    m0 = (Y2[:, :, None] * Z[:, None, :]).reshape(T, n2 * q).mean(0)
    if c == 0:
        E, D = Y2, None
    else:
        Y1 = Y1 - Y1.mean(0)
        fit = Z @ np.linalg.solve(Z.T @ Z, Z.T @ Y1)
        E = Y2 - Y1 @ np.linalg.lstsq(fit, Y2, rcond=None)[0]
        D = np.kron(np.eye(n2), Z.T @ Y1 / T)
    G = (E[:, :, None] * Z[:, None, :]).reshape(T, n2 * q)
    if centered:
        G = G - G.mean(0)
    S = G.T @ G / T
    for l in range(1, L + 1):
        C = G[l:].T @ G[:-l] / T
        S += (1 - l / (L + 1)) * (C + C.T)
    Si = np.linalg.pinv(S)
    m = m0 if c == 0 else m0 - D @ np.linalg.solve(D.T @ Si @ D, D.T @ Si @ m0)
    return float(T * m @ Si @ m), n2 * (q - c)


def select(J, P, Q, T, level=None):
    """Estimates from the J statistics J[L], L = 0, ..., Q - 1. Returns a dict with seq, bic1, bic2, bic3, aic."""
    Ls = [l for l in sorted(J) if not np.isnan(J[l])]
    if not Ls:
        return {c: np.nan for c in ["seq", "bic1", "bic2", "bic3", "aic"]}
    level = 0.05 * np.sqrt(500.0 / T) if level is None else level
    df = {l: (P - l) * (Q - l) for l in Ls}
    seq = next((l for l in Ls if chi2.sf(J[l], df[l]) >= level), Ls[-1] + 1)   # every value rejected: one more
    arg = lambda f, g: min(Ls, key=lambda l: J[l] / f - g(l))
    return {"seq": seq, "bic1": arg(np.log(T), lambda l: df[l]), "bic2": arg(np.log10(T), lambda l: df[l]),
            "bic3": arg(np.log(T), lambda l: (P - l) * (Q + 1)), "aic": arg(1.0, lambda l: 2 * df[l])}


def count_m(X, n_spec=100, L=0, rng=None, level=None, centered=False):
    """Number of all factors in X (T x N). Random split into group one (P) and group two (Q = N // 2, at most 10).
    The first P - l series of group one are the dependent variables, the last l are the regressors (Appendix B).
    Returns a dict of arrays, one estimate for each split and criterion."""
    rng = rng or np.random.default_rng(0)
    T, N = X.shape
    Q = min(N // 2, 10)
    P = N - Q
    out = {c: [] for c in ["seq", "bic1", "bic2", "bic3", "aic"]}
    for _ in range(n_spec):
        perm = rng.permutation(N)
        g, z = X[:, perm[:P]], X[:, perm[P:]]
        J = {l: gmm_j(g[:, :P - l], g[:, P - l:] if l else None, z, L, centered)[0] for l in range(Q)}
        for c, v in select(J, P, Q, T, level).items():
            out[c].append(v)
    return {c: np.array(v, float) for c, v in out.items()}


def count_r(Y, Z, n_spec=100, L=0, rng=None, level=None, centered=False):
    """Number of factors in Y (T x n) that are correlated with the candidate factors Z (T x q)."""
    rng = rng or np.random.default_rng(0)
    T, P = Y.shape
    Q = Z.shape[1]
    out = {c: [] for c in ["seq", "bic1", "bic2", "bic3", "aic"]}
    for _ in range(n_spec):
        y = Y[:, rng.permutation(P)]
        J = {l: gmm_j(y[:, :P - l], y[:, P - l:] if l else None, Z, L, centered)[0] for l in range(min(P, Q))}
        for c, v in select(J, P, Q, T, level).items():
            out[c].append(v)
    return {c: np.array(v, float) for c, v in out.items()}


# ------------------------------------------------------------------ copies without change (paper_checks.py)
def ols_r2(y, X):
    """R squared of a regression of y on X with a constant."""
    A = np.column_stack([np.ones(len(X)), X])
    e = y - A @ np.linalg.lstsq(A, y, rcond=None)[0]
    return 1 - (e @ e) / ((y - y.mean()) @ (y - y.mean()))


def cancorr(A, B):
    """Canonical correlations between the columns of A and of B (both T x something), largest first."""
    A = A - A.mean(0)
    B = B - B.mean(0)
    qa, _ = np.linalg.qr(A)
    qb, _ = np.linalg.qr(B)
    return np.clip(np.linalg.svd(qa.T @ qb, compute_uv=False), 0, 1)


def pcs(Xd, r):
    """First r principal components of the panel Xd (T x N): factors (T x r, unit variance), loadings (N x r), eigenvalues."""
    T, N = Xd.shape
    w, U = np.linalg.eigh(Xd @ Xd.T / (N * T))
    idx = np.argsort(w)[::-1]
    w, U = w[idx], U[:, idx]
    F = np.sqrt(T) * U[:, :r]
    L = Xd.T @ F / T
    return F, L, np.clip(w, 0, None)


def cd_rank(Y, Z, r0, n_start=8, rng=None):
    """Rank test of Cragg and Donald (1997) for the cross-covariance matrix A = E(y z') of two groups of series.
    H0: rank(A) = r0. Statistic: the smallest value of T vec(A_hat - A)' V_hat^{-1} vec(A_hat - A) over all matrices A of rank r0,
    where V_hat is the sample covariance matrix of vec(y_t z_t') (no assumption on the shape of the fourth moments).
    Under H0 it is chi-squared with (p - r0)(q - r0) degrees of freedom. A = B C' with B (p x r0) and C (q x r0); the minimum
    is found by alternating generalized least squares for B and C, from several starting points.
    Returns the statistic, the degrees of freedom and the P value."""
    rng = rng or np.random.default_rng(0)
    Y = Y - Y.mean(0)
    Z = Z - Z.mean(0)
    T, p = Y.shape
    q = Z.shape[1]
    w = (Z[:, :, None] * Y[:, None, :]).reshape(T, q * p)          # vec(y z') with columns stacked: z (x) y
    a = w.mean(0)
    Vinv = np.linalg.inv(np.cov(w.T, bias=True))
    df = (p - r0) * (q - r0)
    if r0 == 0:
        st = float(T * a @ Vinv @ a)
        return st, df, float(chi2.sf(st, df))
    A = a.reshape(q, p).T                                          # p x q
    U, sv, Vt = np.linalg.svd(A)
    starts = [(U[:, :r0] * sv[:r0], Vt[:r0].T)] + [(rng.standard_normal((p, r0)), rng.standard_normal((q, r0))) for _ in range(n_start)]
    Ip, Iq = np.eye(p), np.eye(q)
    best = np.inf
    for B, C in starts:
        old = np.inf
        for it in range(2000):
            M = np.kron(C, Ip)                                     # vec(B C') = (C (x) I_p) vec(B)
            b = np.linalg.lstsq(M.T @ Vinv @ M, M.T @ Vinv @ a, rcond=None)[0]
            B = b.reshape(r0, p).T
            M2 = np.kron(Iq, B)                                    # vec(B C') = (I_q (x) B) vec(C')
            c = np.linalg.lstsq(M2.T @ Vinv @ M2, M2.T @ Vinv @ a, rcond=None)[0]
            C = c.reshape(q, r0)
            e = a - (B @ C.T).T.reshape(-1)
            val = float(T * e @ Vinv @ e)
            if old - val < 1e-10 * max(1.0, val):
                break
            old = val
        best = min(best, val)
    return best, df, float(chi2.sf(best, df))


def cd_sequence(Y, Z, rng=None, n_start=8, both=False):
    """The test for r0 = 0, 1, ..., min(p, q) - 1. Returns a list of (r0, statistic, df, P).
    With both=True the minimum is also searched with the two groups exchanged (the statistic is the same in theory, so
    the smaller of the two values is the better minimum)."""
    out = []
    for r0 in range(min(Y.shape[1], Z.shape[1])):
        st, df, pv = cd_rank(Y, Z, r0, n_start=n_start, rng=rng)
        if both and r0:
            st2 = cd_rank(Z, Y, r0, n_start=n_start, rng=rng)[0]
            if st2 < st:
                st, pv = st2, float(chi2.sf(st2, df))
        out.append((r0, st, df, pv))
    return out


def pick(seq, T):
    """Estimates of the rank from the sequence of tests: the first r0 that is not rejected at 5 percent, at the level of
    Ahn and Perez (2010), 0.05 sqrt(500/T), and the two criteria statistic/f(T) - df with f = ln T and f = log10 T."""
    level = 0.05 * np.sqrt(500.0 / T)
    s05 = next((r for r, st, df, pv in seq if pv >= 0.05), seq[-1][0] + 1)
    sap = next((r for r, st, df, pv in seq if pv >= level), seq[-1][0] + 1)
    b1 = min(seq, key=lambda x: x[1] / np.log(T) - x[2])[0]
    b2 = min(seq, key=lambda x: x[1] / np.log10(T) - x[2])[0]
    return {"seq 5%": s05, "seq AP level": sap, "BIC1 form": b1, "BIC2 form": b2}


def anderson(Y, Z):
    """Likelihood ratio test of Anderson (1951) from the canonical correlations, with the Bartlett factor. It assumes
    homoskedastic normal errors. Returns the canonical correlations and a list of (r0, statistic, df, P)."""
    T, p = Y.shape
    q = Z.shape[1]
    rho = cancorr(Y, Z)
    out = []
    for r0 in range(min(p, q)):
        st = -(T - 1 - (p + q + 1) / 2) * np.log(1 - rho[r0:] ** 2).sum()
        df = (p - r0) * (q - r0)
        out.append((r0, float(st), df, float(chi2.sf(st, df))))
    return rho, out


def cd_factor(X, k0, n_start=12, rng=None):
    """The test of the rates literature (Gurkaynak, Sack and Swanson 2005, appendix, eq. A3; Swanson 2021): Cragg and Donald
    (1997) applied to one panel. H0: Cov(x) = L L' + D with L (n x k0) and D diagonal, that is k0 factors and noise that is
    uncorrelated across series. W = T [s - sigma(theta)]' G^{-1} [s - sigma(theta)], minimized over L and D, where s = vech of
    the sample covariance matrix and G is the sample covariance matrix of vech(x_t x_t') (fourth moments, no normality).
    Degrees of freedom: n(n+1)/2 - (n k0 + n) + k0(k0-1)/2. Returns statistic, df, P (nan when df is not positive).
    (k0 is the letter of the rates papers; it is m0 in the rest of this file.)"""
    rng = rng or np.random.default_rng(0)
    T, n = X.shape
    Xc = X - X.mean(0)
    i0, i1 = np.tril_indices(n)
    w = Xc[:, i0] * Xc[:, i1]
    s = w.mean(0)
    G = np.cov(w.T, bias=True)
    Lc = np.linalg.cholesky(np.linalg.inv(G))
    df = n * (n + 1) // 2 - (n * k0 + n) + k0 * (k0 - 1) // 2
    if df <= 0:
        return np.nan, df, np.nan
    S = Xc.T @ Xc / T
    val, vec = np.linalg.eigh(S)
    val, vec = val[::-1], vec[:, ::-1]

    def resid(th):
        L = th[:n * k0].reshape(n, k0)
        Sig = L @ L.T + np.diag(th[n * k0:])
        return Lc.T @ (s - Sig[i0, i1])

    lo = np.concatenate([np.full(n * k0, -np.inf), np.zeros(n)])
    hi = np.full(n * k0 + n, np.inf)
    best = np.inf
    for j in range(n_start):
        if k0:
            L0 = vec[:, :k0] * np.sqrt(np.clip(val[:k0] - val[k0:].mean(), 1e-8, None))
            if j:
                L0 = L0 + 0.3 * np.sqrt(np.diag(S))[:, None] * rng.standard_normal((n, k0)) / np.sqrt(k0)
        else:
            L0 = np.zeros((n, 0))
        psi0 = np.clip(np.diag(S - L0 @ L0.T), 0.05 * np.diag(S), None) * (1 if j == 0 else rng.uniform(0.5, 1.5, n))
        o = least_squares(resid, np.concatenate([L0.ravel(), psi0]), bounds=(lo, hi), xtol=1e-12, ftol=1e-12, gtol=1e-10, max_nfev=4000)
        best = min(best, float(T * (o.fun ** 2).sum()))
    return best, df, float(chi2.sf(best, df))


# ------------------------------------------------------------------ new in this file
def cd_prep(X):
    """The moments that the test of the literature needs (computed once for a panel)."""
    T, n = X.shape
    Xc = X - X.mean(0)
    i0, i1 = np.tril_indices(n)
    w = Xc[:, i0] * Xc[:, i1]
    S = Xc.T @ Xc / T
    val, vec = np.linalg.eigh(S)
    return {"T": T, "n": n, "i0": i0, "i1": i1, "s": w.mean(0), "LcT": np.linalg.cholesky(np.linalg.inv(np.cov(w.T, bias=True))).T,
            "S": S, "val": val[::-1], "vec": vec[:, ::-1]}


def cd_fast(X, m0, n_start=12, rng=None, prep=None, full=False):
    """The same statistic as cd_factor, with the same starting values, and with the analytic Jacobian (it is faster).
    Returns statistic, df, P; with full=True also the loadings and the noise variances at the minimum."""
    rng = rng or np.random.default_rng(0)
    p = prep or cd_prep(X)
    T, n, i0, i1, s, LcT, S, val, vec = (p[k] for k in ["T", "n", "i0", "i1", "s", "LcT", "S", "val", "vec"])
    df = n * (n + 1) // 2 - (n * m0 + n) + m0 * (m0 - 1) // 2
    if df <= 0:
        return (np.nan, df, np.nan, None, None) if full else (np.nan, df, np.nan)
    M = len(s)
    rows = np.arange(M)
    dg = i0 == i1

    def resid(th):
        L = th[:n * m0].reshape(n, m0)
        Sig = L @ L.T + np.diag(th[n * m0:])
        return LcT @ (s - Sig[i0, i1])

    def jac(th):
        L = th[:n * m0].reshape(n, m0)
        J = np.zeros((M, n * m0 + n))
        for j in range(m0):
            J[rows, i0 * m0 + j] += L[i1, j]
            J[rows, i1 * m0 + j] += L[i0, j]
        J[rows[dg], n * m0 + i0[dg]] = 1.0
        return -LcT @ J

    lo = np.concatenate([np.full(n * m0, -np.inf), np.zeros(n)])
    hi = np.full(n * m0 + n, np.inf)
    best, arg = np.inf, None
    for j in range(n_start):
        if m0:
            L0 = vec[:, :m0] * np.sqrt(np.clip(val[:m0] - val[m0:].mean(), 1e-8, None))
            if j:
                L0 = L0 + 0.3 * np.sqrt(np.diag(S))[:, None] * rng.standard_normal((n, m0)) / np.sqrt(m0)
        else:
            L0 = np.zeros((n, 0))
        psi0 = np.clip(np.diag(S - L0 @ L0.T), 0.05 * np.diag(S), None) * (1 if j == 0 else rng.uniform(0.5, 1.5, n))
        o = least_squares(resid, np.concatenate([L0.ravel(), psi0]), jac=jac, bounds=(lo, hi), xtol=1e-12, ftol=1e-12, gtol=1e-10, max_nfev=4000)
        v = float(T * (o.fun ** 2).sum())
        if v < best:
            best, arg = v, o.x
    if full:
        return best, df, float(chi2.sf(best, df)), arg[:n * m0].reshape(n, m0), arg[n * m0:]
    return best, df, float(chi2.sf(best, df))


def cd_min(X, m0, n_b=12, n_u=12, rng=None, prep=None, quick=False):
    """The statistic of the test of the literature with a wider search (new in this file). The objective has several local
    minima, most of them with one or more noise variances at zero.
    Search 1: the problem with the bound (noise variances not negative) from n_b starting points, as in cd_factor.
    Search 2: the problem without the bound from n_u starting points; then the problem with the bound, started from each of
    these solutions with its negative variances set to zero.
    Returns W (the smallest value with the bound), df, P and a dict with: 'first' = the value from the first starting point
    (principal components), 'share' = the share of the search 1 runs that end at W, 'free' = the smallest value without the
    bound, 'zero' = the number of noise variances below 0.001 of the variance of their series at the minimum.
    quick=True (used in the simulation): the runs without the bound stop early (they only supply starting points), so
    'free' is then not exact."""
    rng = rng or np.random.default_rng(0)
    p = prep or cd_prep(X)
    T, n, i0, i1, s, LcT, S, val, vec = (p[k] for k in ["T", "n", "i0", "i1", "s", "LcT", "S", "val", "vec"])
    df = n * (n + 1) // 2 - (n * m0 + n) + m0 * (m0 - 1) // 2
    if df <= 0:
        return np.nan, df, np.nan, {}
    M = len(s)
    rows = np.arange(M)
    dg = i0 == i1

    def resid(th):
        L = th[:n * m0].reshape(n, m0)
        Sig = L @ L.T + np.diag(th[n * m0:])
        return LcT @ (s - Sig[i0, i1])

    def jac(th):
        L = th[:n * m0].reshape(n, m0)
        J = np.zeros((M, n * m0 + n))
        for j in range(m0):
            J[rows, i0 * m0 + j] += L[i1, j]
            J[rows, i1 * m0 + j] += L[i0, j]
        J[rows[dg], n * m0 + i0[dg]] = 1.0
        return -LcT @ J

    lo = np.concatenate([np.full(n * m0, -np.inf), np.zeros(n)])
    hi = np.full(n * m0 + n, np.inf)
    def solve(x0, bound):
        if quick and not bound:
            return least_squares(resid, x0, jac=jac, bounds=(-hi, hi), xtol=1e-6, ftol=1e-6, gtol=1e-6, max_nfev=60)
        return least_squares(resid, x0, jac=jac, bounds=(lo if bound else -hi, hi), xtol=1e-12, ftol=1e-12, gtol=1e-10, max_nfev=4000)

    def start(j):
        if m0:
            L0 = vec[:, :m0] * np.sqrt(np.clip(val[:m0] - val[m0:].mean(), 1e-8, None))
            if j:
                L0 = L0 + 0.3 * np.sqrt(np.diag(S))[:, None] * rng.standard_normal((n, m0)) / np.sqrt(m0)
        else:
            L0 = np.zeros((n, 0))
        psi0 = np.clip(np.diag(S - L0 @ L0.T), 0.05 * np.diag(S), None) * (1 if j == 0 else rng.uniform(0.5, 1.5, n))
        return np.concatenate([L0.ravel(), psi0])

    v1, best, arg = [], np.inf, None
    for j in range(n_b if m0 else 1):                               # search 1 (m0 = 0: the problem is convex, one start)
        o = solve(start(j), True)
        v1.append(float(T * (o.fun ** 2).sum()))
        if v1[-1] < best:
            best, arg = v1[-1], o.x
    free, seen = np.inf, []
    for j in range(n_u if m0 else 0):                               # search 2
        o = solve(start(j), False)
        v = float(T * (o.fun ** 2).sum())
        free = min(free, v)
        if any(abs(v - u) < 1e-6 * max(1.0, v) for u in seen):
            continue
        seen.append(v)
        x0 = o.x.copy()
        x0[n * m0:] = np.clip(x0[n * m0:], 0, None)
        o2 = solve(x0, True)
        v2 = float(T * (o2.fun ** 2).sum())
        if v2 < best:
            best, arg = v2, o2.x
    v1 = np.array(v1)
    info = {"first": float(v1[0]), "share": float((v1 < best + 1e-4 * max(1.0, best)).mean()), "free": float(free) if m0 else float(best),
            "zero": int((arg[n * m0:] < 1e-3 * np.diag(S)).sum()), "psi": arg[n * m0:] / np.diag(S), "L": arg[:n * m0].reshape(n, m0),
            "values": v1}
    return best, df, float(chi2.sf(best, df)), info


def cd_table(X, n_start=40, rng=None, cap=None, info=False, n_u=None):
    """The test for m0 = 0, 1, ... while the degrees of freedom are positive. Returns a list of (m0, W, df, P);
    with info=True also the list of the dicts of cd_min. n_u: starting points without the bound (default: n_start)."""
    prep = cd_prep(X)
    out, infos, m0 = [], [], 0
    while cap is None or m0 <= cap:
        st, df, pv, inf_ = cd_min(X, m0, n_start, n_start if n_u is None else n_u, rng, prep)
        if df <= 0:
            break
        out.append((m0, st, df, pv))
        infos.append(inf_)
        m0 += 1
    return (out, infos) if info else out


def first_ok(seq, level=0.05):
    """The first value that the test does not reject; '> cap' when every value that can be tested is rejected."""
    return next((str(v) for v, st, df, pv in seq if pv >= level), f"> {seq[-1][0]}")


def ap_j_m(X, n, rng):
    """As count_m, and it also returns the J statistics of every split (n x Q)."""
    T, N = X.shape
    Q = min(N // 2, 10)
    P = N - Q
    est, Js = {c: [] for c in CRIT}, []
    for _ in range(n):
        perm = rng.permutation(N)
        g, z = X[:, perm[:P]], X[:, perm[P:]]
        J = {l: gmm_j(g[:, :P - l], g[:, P - l:] if l else None, z)[0] for l in range(Q)}
        Js.append([J[l] for l in range(Q)])
        sel = select(J, P, Q, T)
        for c in CRIT:
            est[c].append(sel[c])
    return {c: np.array(v, float) for c, v in est.items()}, np.array(Js), P, Q


def ap_j_r(Y, Z, n, rng):
    """As count_r, and it also returns the J statistics of every order (n x min(P, Q))."""
    T, P = Y.shape
    Q = Z.shape[1]
    est, Js = {c: [] for c in CRIT}, []
    for _ in range(n):
        y = Y[:, rng.permutation(P)]
        J = {l: gmm_j(y[:, :P - l], y[:, P - l:] if l else None, Z)[0] for l in range(min(P, Q))}
        Js.append([J[l] for l in range(min(P, Q))])
        sel = select(J, P, Q, T)
        for c in CRIT:
            est[c].append(sel[c])
    return {c: np.array(v, float) for c, v in est.items()}, np.array(Js), P, Q


def j_lines(Js, P, Q, T, pad="      "):
    """Text lines for the J statistics over the random splits or orders."""
    level = 0.05 * np.sqrt(500.0 / T)
    L = Js.shape[1]
    df = [(P - l) * (Q - l) for l in range(L)]
    med = np.nanmedian(Js, 0)
    pv = chi2.sf(Js, df)
    return [pad + "L (number of factors under test): " + "".join(f"{l:>9d}" for l in range(L)),
            pad + "degrees of freedom:               " + "".join(f"{d:>9d}" for d in df),
            pad + "median J over the splits:         " + "".join(f"{v:9.1f}" for v in med),
            pad + "P of the median J:                " + "".join(f"{chi2.sf(v, d):9.4f}" for v, d in zip(med, df)),
            pad + "share of splits that reject at 5%:" + "".join(f"{v:9.2f}" for v in (pv < 0.05).mean(0)),
            pad + f"share that reject at {level:.4f}:    " + "".join(f"{v:9.2f}" for v in (pv < level).mean(0))]


def all_splits(X):
    """Every split of the eight series (columns as S8) into 4 and 4, and every choice of the L regressors in group one:
    a frame with the J statistic, its P value, and where the three Treasury yields (columns 5, 6, 7) are."""
    import itertools
    rows = []
    for g1 in itertools.combinations(range(8), 4):
        g2 = [i for i in range(8) if i not in g1]
        for L in range(4):
            for reg in itertools.combinations(g1, L):
                dep = [i for i in g1 if i not in reg]
                J = gmm_j(X[:, dep], X[:, list(reg)] if L else None, X[:, g2])[0]
                rows.append({"group_one": " ".join(S8[i] for i in g1), "L": L, "regressors": " ".join(S8[i] for i in reg), "J": J,
                             "P": float(chi2.sf(J, (4 - L) ** 2)), "yields_in_one_group": len({5, 6, 7} & set(g1)) in (0, 3),
                             "y5_y10_same_group": (6 in g1) == (7 in g1)})
    return pd.DataFrame(rows)


def load():
    """USMPD statements with a flag for Swanson's dates, and Swanson's table of dates and factors."""
    st = pd.read_excel(USMPD, sheet_name="Statements")
    st["Date"] = pd.to_datetime(st["Date"])
    sw = pd.read_excel(SWANSON, sheet_name="Data", header=None, skiprows=2, usecols="B:F")
    sw.columns = ["date", "ffr", "fg", "lsap", "neg_lsap"]
    sw = sw.dropna(subset=["date"]).reset_index(drop=True)
    sw["date"] = pd.to_datetime(sw["date"])
    st["swanson"] = st["Date"].isin(set(sw["date"]))
    return st.reset_index(drop=True), sw


def samples(st):
    """The samples of steps 3 and 4: key -> (label, frame)."""
    A = st[st["swanson"]]
    d = A["Date"]
    no911 = st[st["Date"] != "2001-09-17"]
    return {"A": ("Swanson's dates in USMPD, Feb 1994 to June 2019", A),
            "A_no_18mar2009": ("the same without 18 March 2009", A[d != "2009-03-18"]),
            "A_scheduled": ("the same, scheduled meetings only", A[A["Unscheduled"] == 0]),
            "pre2009": ("Swanson's dates, Feb 1994 to Dec 2008", A[d < "2009-01-01"]),
            "from2009": ("Swanson's dates, Jan 2009 to June 2019", A[d >= "2009-01-01"]),
            "all": ("all USMPD statements without 17 Sep 2001, Feb 1994 to Sep 2026", no911),
            "all_scheduled": ("all scheduled USMPD statements, Feb 1994 to Sep 2026", no911[no911["Unscheduled"] == 0])}


def mat(frame, cols):
    return frame[cols].astype(float).dropna().values


# ------------------------------------------------------------------------------------------------ step 2
def step_panel():
    st, sw = load()
    A = st[st["swanson"]]
    X = mat(A, S8)
    T = len(X)
    F = sw.set_index("date").loc[A["Date"], ["ffr", "fg", "lsap"]].values
    d = A["Date"]
    lines = ["ECN 593, step 2. Swanson's panel rebuilt from USMPD. Script: code/ecn593_checks.py panel.",
             "Swanson (2021): 241 announcements, July 1991 to June 2019, eight series: MP1, MP2, ED2, ED3, ED4 and the 2, 5 and 10 year",
             "Treasury yields, 30-minute windows, data from Federal Reserve Board staff. His matrix of the eight series is not public.",
             "His spreadsheet (pre-and-post-ZLB-factors-extended.xlsx) holds the 241 dates and his three estimated factors.",
             "USMPD (sheet Statements): the same eight series for FOMC statements from February 1994, with a flag for unscheduled ones.", "",
             f"Dates in Swanson's file: {len(sw)}, {sw['date'].min().date()} to {sw['date'].max().date()}. Before February 1994 (not in USMPD): {int((sw['date'] < '1994-02-01').sum())}.",
             f"Swanson's dates from February 1994: {int((sw['date'] >= '1994-02-01').sum())}. Of these in USMPD: {len(A)} (unscheduled: {int(A['Unscheduled'].sum())}).",
             "USMPD statements to June 2019 that are not in Swanson's file: "
             + ", ".join(str(x.date()) for x in st.loc[(st["Date"] <= "2019-06-30") & ~st["swanson"], "Date"]) + " (17 Sep 2001 is the date he leaves out).",
             f"Events with all eight series: T = {T}. Swanson's T is 241; the 28 announcements of 1991 to 1993 are missing here.",
             f"By period: Feb 1994 to Dec 2008: {int((d < '2009-01-01').sum())}; Jan 2009 to Oct 2015: {int(((d >= '2009-01-01') & (d <= '2015-10-31')).sum())}; "
             f"Dec 2015 to June 2019: {int((d > '2015-10-31').sum())}.",
             f"All USMPD statements: {len(st)}, {st['Date'].min().date()} to {st['Date'].max().date()} (unscheduled: {int(st['Unscheduled'].sum())}).", "",
             "How close are the USMPD series to Swanson's data? His factors are linear combinations of his eight series (principal",
             "components of the standardized series, then a rotation). So a regression of each of his factors on his own eight series has",
             f"an R squared of one. The same regression on the eight USMPD series, {T} common events:"]
    rows = []
    for j, name in enumerate(["federal funds rate factor", "forward guidance factor", "LSAP factor"]):
        r2 = ols_r2(F[:, j], X)
        lines.append(f"   {name:26s} R squared {r2:.4f}")
        rows.append({"check": "Swanson factor on eight USMPD series", "item": name, "value": r2})
    cc = cancorr(F, X)
    Fpc, Lpc, w = pcs(std(X), 3)
    cc3 = cancorr(F, Fpc)
    dv = d.reset_index(drop=True)
    uns = A["Unscheduled"].values == 1
    lines.append("   The same regression inside a period (R squared for the three factors; standard deviation of his factors in the period):")
    for lab, mk in [("Feb 1994 to Dec 2008", (dv < "2009-01-01").values), ("Jan 2009 to Oct 2015", ((dv >= "2009-01-01") & (dv <= "2015-10-31")).values),
                    ("Dec 2015 to June 2019", (dv > "2015-10-31").values), ("scheduled meetings only", ~uns)]:
        r2s = [ols_r2(F[mk, j], X[mk]) for j in range(3)]
        lines.append(f"      {lab:24s} T {int(mk.sum()):3d}: " + fmt(r2s) + " | " + fmt([F[mk, j].std(ddof=1) for j in range(3)], d=2))
        for j, nm in enumerate(["ffr", "fg", "lsap"]):
            rows.append({"check": f"Swanson factor on eight USMPD series, {lab}", "item": nm, "value": r2s[j]})
    Bm = np.column_stack([np.ones(T), X])
    res = F - Bm @ np.linalg.lstsq(Bm, F, rcond=None)[0]
    lines.append("   The events with the largest gap between his factor and the fit from USMPD (u = unscheduled), and their share of the squared gaps:")
    for j, nm in enumerate(["federal funds rate factor", "forward guidance factor", "LSAP factor"]):
        top = np.argsort(-np.abs(res[:, j]))[:5]
        lines.append(f"      {nm}: " + ", ".join(f"{dv[i].date()}{'u' if uns[i] else ''}" for i in top) + f" ({(res[top, j] ** 2).sum() / (res[:, j] ** 2).sum():.2f})")
    lines += ["   canonical correlations between his three factors and the eight USMPD series: " + fmt(cc, d=4),
              "   canonical correlations between his three factors and the first three principal components of the USMPD panel: " + fmt(cc3, d=4), "",
              "The other way round: R squared of each USMPD series on Swanson's three factors (how much three factors explain):"]
    for i, c in enumerate(S8):
        r2 = ols_r2(X[:, i], F)
        lines.append(f"   {c:7s} {r2:.3f}")
        rows.append({"check": "USMPD series on Swanson's three factors", "item": c, "value": r2})
    ev = np.linalg.eigvalsh(np.corrcoef(X.T))[::-1]
    lines += ["", f"Eigenvalues of the correlation matrix of the eight series (T = {T}), as shares of their sum: " + fmt(ev / ev.sum()),
              "Standard deviation of each series in basis points: " + ", ".join(f"{c} {100 * X[:, i].std(ddof=1):.1f}" for i, c in enumerate(S8)),
              "Event sizes (root mean square of the eight standardized series): median "
              + f"{np.median(np.sqrt((std(X) ** 2).mean(1))):.2f}, 90th percentile {np.percentile(np.sqrt((std(X) ** 2).mean(1)), 90):.2f}, "
              + f"largest {np.sqrt((std(X) ** 2).mean(1)).max():.2f} on {d.iloc[int(np.argmax((std(X) ** 2).mean(1)))].date()}."]
    for i, v in enumerate(cc):
        rows.append({"check": "canonical correlation, factors and eight series", "item": i + 1, "value": v})
    for i, v in enumerate(cc3):
        rows.append({"check": "canonical correlation, factors and three principal components", "item": i + 1, "value": v})
    for i, v in enumerate(ev / ev.sum()):
        rows.append({"check": "eigenvalue share", "item": i + 1, "value": v})
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "panel_checks.csv"), index=False)
    keep = A[["Date", "Unscheduled"] + S8 + ["UST3M", "UST30Y"]].copy()
    keep[["swanson_ffr", "swanson_fg", "swanson_lsap"]] = F
    keep.to_csv(os.path.join(OUT, "panel_swanson_dates.csv"), index=False)
    write("panel.txt", lines)


# ------------------------------------------------------------------------------------------------ step 3
def step_cd(n_start=30):
    st, _ = load()
    rng = np.random.default_rng(2026120601)
    lines = ["ECN 593, step 3. The test of the rates literature. Script: code/ecn593_checks.py cd.",
             "Gurkaynak, Sack and Swanson (2005, appendix) and Swanson (2021, Section 2): X = F L + e with m0 factors and noise that is",
             "uncorrelated across series. H0: Cov(x) = L'L + D with D diagonal. W = T [s - sigma]' G^{-1} [s - sigma], minimized over L and D;",
             "s = vech of the sample covariance matrix, G = sample covariance matrix of vech(x_t x_t').",
             "Degrees of freedom: n(n+1)/2 - (n m0 + n) + m0(m0-1)/2. The papers write k0 for m0.",
             "The statistic does not change when a series is multiplied by a constant. 'not scaled' = the series as they are.",
             "'scaled' = each series standardized, then each event divided by the root mean square of its values (the term paper's scaling).",
             "Estimate: the first m0 that is not rejected.",
             f"The search (function cd_min): {n_start} starting points with the bound that noise variances are not negative, and {n_start} without the",
             "bound, each followed by a run with the bound. W is the smallest value with the bound.",
             "'W, first start': the value from the first starting point alone (principal components). 'share of starts': the share of the",
             "starting points with the bound that end at W. 'W without bound': the smallest value when noise variances may be negative.",
             "'zero variances': the number of series whose fitted noise variance is below 0.001 of the variance of the series.", ""]
    rows = []
    sam = samples(st)
    for cols, cname in [(S8, "Swanson's eight series"), (FUT5, "the five futures of GSS (2005)")]:
        lines.append(f"{cname}: " + " ".join(cols))
        for key, (label, frame) in sam.items():
            d = mat(frame, cols)
            T = len(d)
            for sname, W in [("not scaled", d), ("scaled", scaled(d))]:
                if sname == "scaled" and key not in ("A", "all"):
                    continue
                seq, infos = cd_table(W, n_start, rng, info=True)
                first = [(v, i_["first"], df, float(chi2.sf(i_["first"], df))) for (v, s_, df, pv), i_ in zip(seq, infos)]
                lines.append(f"   {label}; {sname}; T = {T}. Estimate at 5 percent: {first_ok(seq)}; at 1 percent: {first_ok(seq, 0.01)}"
                             f"; with the first starting point only: {first_ok(first)}")
                lines.append("      m0:                 " + "".join(f"{v:>10d}" for v, *_ in seq))
                lines.append("      W:                  " + "".join(f"{s_:10.1f}" for _, s_, _, _ in seq))
                lines.append("      degrees of freedom: " + "".join(f"{df:10d}" for _, _, df, _ in seq))
                lines.append("      P:                  " + "".join(f"{pv:10.4f}" for _, _, _, pv in seq))
                lines.append("      W, first start:     " + "".join(f"{s_:10.1f}" for _, s_, _, _ in first))
                lines.append("      P, first start:     " + "".join(f"{pv:10.4f}" for _, _, _, pv in first))
                lines.append("      share of starts:    " + "".join(f"{i_['share']:10.2f}" for i_ in infos))
                lines.append("      W without bound:    " + "".join(f"{i_['free']:10.1f}" for i_ in infos))
                lines.append("      zero variances:     " + "".join(f"{i_['zero']:10d}" for i_ in infos))
                if key == "A" and sname == "not scaled" and cols == S8:
                    lines.append("      Swanson (2021), Table 2, T = 241, July 1991 to June 2019:")
                    lines.append("      W:                  " + "".join(f"{s_:10.1f}" for _, s_, _, _ in SWANSON_T2))
                    lines.append("      P:                  " + "".join(f"{pv:10.4f}" for _, _, _, pv in SWANSON_T2))
                for (v, s_, df, pv), i_ in zip(seq, infos):
                    rows.append({"series": cname, "N": len(cols), "sample": key, "label": label, "scaling": sname, "T": T, "m0": v, "W": s_, "df": df, "P": pv,
                                 "estimate_5pct": first_ok(seq), "estimate_1pct": first_ok(seq, 0.01), "W_first_start": i_["first"],
                                 "P_first_start": float(chi2.sf(i_["first"], df)), "estimate_first_start": first_ok(first), "share_of_starts": i_["share"],
                                 "W_without_bound": i_["free"], "zero_variances": i_["zero"],
                                 "noise_shares": " ".join(f"{x:.3f}" for x in i_["psi"])})
        lines.append("")
    # the copied function of 25 November on the main sample, as a check of the faster version
    d = mat(sam["A"][1], S8)
    old = [cd_factor(d, m0, 12, np.random.default_rng(1)) for m0 in range(5)]
    lines += ["Check of the search: the function cd_factor of 25 November (numerical derivatives, 12 starting points) on the first sample,",
              "W for m0 = 0, ..., 4: " + fmt([o[0] for o in old], d=3)]
    lines += ["", "Published results. Swanson (2021), Table 2: W = 92.8 (28 df), 56.8 (20), 28.5 (13), 11.7 (7); P = 7.2e-9, 0.00002, 0.008, 0.111; three factors.",
              "GSS, working paper of November 2004, Table 2 (five futures, 133 announcements, Jan 1990 to May 2004): W = 35.19 (10 df, P 0.0001),",
              "15.45 (5 df, P 0.009), 2.11 (1 df, P 0.146); two factors."]
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "cd_test.csv"), index=False)
    write("cd_test.txt", lines)


def step_search(n=200):
    """How hard the search of the test is: the values that n standard starting points reach, main sample."""
    st, _ = load()
    d = mat(samples(st)["A"][1], S8)
    prep = cd_prep(d)
    rng = np.random.default_rng(2026120605)
    lines = ["ECN 593, step 3, addition. The search of the test of the literature. Script: code/ecn593_checks.py search.",
             f"Sample: Swanson's dates in USMPD, T = {len(d)}, eight series, not scaled.",
             f"For each m0: {n} starting points with the bound on the noise variances (principal components, then random changes of them,",
             "as in cd_factor). 'share at W': the share of the starting points that end at the smallest value W of step 3.",
             "'values': the distinct end values (rounded to 0.1) with the share of the starting points at each.", ""]
    rows = []
    for m0 in [1, 2, 3, 4]:
        best = cd_min(d, m0, 30, 30, np.random.default_rng(1), prep)[0]
        ends = cd_min(d, m0, n, 0, rng, prep)[3]["values"]          # end value of each starting point; the first is principal components
        best = min(best, float(ends.min()))
        u, c = np.unique(np.round(ends, 1), return_counts=True)
        share = float((ends < best + 1e-3 * max(1.0, best)).mean())
        lines.append(f"   m0 {m0}: W {best:.1f}; first starting point {ends[0]:.1f}; share at W {share:.2f}; "
                     "values " + ", ".join(f"{a:.1f} ({b / n:.2f})" for a, b in zip(u[:6], c[:6])))
        rows.append({"m0": m0, "W": best, "first_start": float(ends[0]), "share_at_W": share, "starts": n})
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "cd_search.csv"), index=False)
    write("cd_search.txt", lines)


# ------------------------------------------------------------------------------------------------ step 4
def step_ap(n=300):
    st, _ = load()
    lines = ["ECN 593, step 4. Ahn and Perez (2010) on the same data. Script: code/ecn593_checks.py ap.",
             "Model: x_t = a + B f_t + e_t. The series are split into two groups. The errors of group one are uncorrelated with the errors",
             "of group two; inside a group they may be correlated. Then the cross-covariance matrix of the two groups has rank m.",
             "J(L): GMM test that L factors are enough, chi-squared with (P - L)(Q - L) degrees of freedom (P series in group one, Q in group two).",
             "Estimates: seq = sequential test at the level 0.05 sqrt(500/T) (when every L is rejected: one more than the largest L);",
             "bic1, bic2, bic3 = the criteria of the paper. The criteria can reach at most min(P, Q) - 1.",
             f"Each line with shares: the estimates over {n} random splits (one panel) or {n} random orders of group one (two markets).",
             "'not scaled' = the series as they are. 'scaled' = each event divided by the root mean square of its standardized values.", ""]
    rows = []
    sam = samples(st)
    for key in ["A", "A_no_18mar2009", "A_scheduled", "pre2009", "from2009", "all", "all_scheduled"]:
        label, frame = sam[key]
        for sname in ["not scaled", "scaled"]:
            if sname == "scaled" and key not in ("A", "all"):
                continue
            f = (lambda v: v) if sname == "not scaled" else scaled
            lines.append(f"{label}; {sname}")
            # (a) one panel, random splits
            d = f(mat(frame, S8))
            T = len(d)
            est, Js, P, Q = ap_j_m(d, n, np.random.default_rng(2026120610))
            lines.append(f"   (a) one panel, Swanson's eight series, random splits into {P} and {Q}; T = {T}; level {0.05 * np.sqrt(500 / T):.4f}; the criteria can reach {Q - 1}")
            lines.append("      estimates: " + "   ".join(f"{c} {{{shares(est[c])}}}" for c in CRIT))
            lines += j_lines(Js, P, Q, T)
            rows.append({"sample": key, "scaling": sname, "design": "one panel 4 and 4", "T": T, **{c: int(mode(est[c])) for c in CRIT},
                         **{f"{c}_share": float((est[c] == mode(est[c])).mean()) for c in CRIT}, **{f"medJ{l}": float(np.nanmedian(Js[:, l])) for l in range(Js.shape[1])}})
            # (b), (c) two markets
            for tag, ycols, zcols in [("(b) two markets, his eight series: five futures (group one) and three yields (group two)", FUT5, UST3),
                                      ("(c) two markets: five futures and five yields (3 months, 2, 5, 10, 30 years)", FUT5, UST5)]:
                d = f(mat(frame, ycols + zcols))
                T = len(d)
                Y, Z = d[:, :len(ycols)], d[:, len(ycols):]
                est, Js, P, Q = ap_j_r(Y, Z, n, np.random.default_rng(2026120611))
                rho, an = anderson(Y, Z)
                seq = cd_sequence(Y, Z, np.random.default_rng(2026120612), n_start=40, both=True)
                lines.append(f"   {tag}; T = {T}; the criteria can reach {min(P, Q) - 1}")
                lines.append("      canonical correlations: " + fmt(rho))
                lines.append("      estimates: " + "   ".join(f"{c} {{{shares(est[c])}}}" for c in CRIT))
                lines += j_lines(Js, P, Q, T)
                lines.append("      Cragg and Donald rank test of the cross-covariance matrix (statistic, P): "
                             + "   ".join(f"r0 {r}: {s_:.1f} ({pv:.4f})" for r, s_, df, pv in seq) + " | estimates: " + ", ".join(f"{k_} {v}" for k_, v in pick(seq, T).items()))
                lines.append("      Anderson likelihood ratio test from the canonical correlations (statistic, P): "
                             + "   ".join(f"r0 {r}: {s_:.1f} ({pv:.4f})" for r, s_, df, pv in an) + " | estimates: " + ", ".join(f"{k_} {v}" for k_, v in pick(an, T).items()))
                rows.append({"sample": key, "scaling": sname, "design": f"two markets {len(ycols)} and {len(zcols)}", "T": T, **{c: int(mode(est[c])) for c in CRIT},
                             **{f"{c}_share": float((est[c] == mode(est[c])).mean()) for c in CRIT}, **{f"medJ{l}": float(np.nanmedian(Js[:, l])) for l in range(Js.shape[1])},
                             **{f"cc{i + 1}": float(v) for i, v in enumerate(rho)}, **{f"CD{r}": s_ for r, s_, df, pv in seq}, **{f"P_CD{r}": pv for r, s_, df, pv in seq},
                             "CD_seq5": pick(seq, T)["seq 5%"], "CD_seqAP": pick(seq, T)["seq AP level"]})
            lines.append("")
    # (d) where the third factor shows up: all 70 splits of the eight series, by the place of the three Treasury yields
    lines += ["(d) All 70 splits of Swanson's eight series into 4 and 4, with every choice of the L regressors; series not scaled.",
              "    Cells: share of the tests that reject L factors at 5 percent [median J]. Degrees of freedom: 16, 9, 4, 1 for L = 0, 1, 2, 3.",
              "    'yields in one group': the 2, 5 and 10 year yields are all in the same group (10 splits). Then the other group holds futures only."]
    srows = []
    for key in ["A", "A_scheduled", "pre2009", "from2009", "all"]:
        label, frame = sam[key]
        d = mat(frame, S8)
        df = all_splits(d)
        lines.append(f"   {label}; T = {len(d)}")
        for lab, mk in [("all splits", np.ones(len(df), bool)), ("yields in one group", df["yields_in_one_group"].values),
                        ("yields not in one group", ~df["yields_in_one_group"].values), ("5 and 10 year yields in the same group", df["y5_y10_same_group"].values),
                        ("5 and 10 year yields in different groups", ~df["y5_y10_same_group"].values)]:
            g = df[mk]
            lines.append(f"      {lab:41s} ({g['group_one'].nunique():2d} splits): "
                         + "   ".join(f"L={L}: {(g[g['L'] == L]['P'] < 0.05).mean():.2f} [{g[g['L'] == L]['J'].median():5.1f}]" for L in range(4)))
            for L in range(4):
                srows.append({"sample": key, "T": len(d), "splits": lab, "n_splits": g["group_one"].nunique(), "L": L, "tests": int((g["L"] == L).sum()),
                              "share_rejected_5pct": float((g[g["L"] == L]["P"] < 0.05).mean()), "median_J": float(g[g["L"] == L]["J"].median())})
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "ahn_perez.csv"), index=False)
    pd.DataFrame(srows).to_csv(os.path.join(OUT, "ahn_perez_splits.csv"), index=False)
    write("ahn_perez.txt", lines)


# ------------------------------------------------------------------------------------------------ step 5
def step_series(n=300, cd_max_n=12, n_start=12, n_u=4):
    st, _ = load()
    A = st[st["swanson"]]
    t0 = time.time()
    lines = ["ECN 593, step 5. Both methods against the number of series. Script: code/ecn593_checks.py series.",
             "Sample: Swanson's dates in USMPD, Feb 1994 to June 2019. Series not scaled.",
             "One panel: N = 5 is the set of GSS (2005): " + " ".join(FUT5) + ". Then one series is added at a time: " + " ".join(ADD) + ".",
             "N = 8 is the set of Swanson (2021).",
             "CD: the test of the literature, first m0 not rejected at 5 percent ('> c' = every value that can be tested is rejected; c is the cap).",
             f"It is computed up to N = {cd_max_n}: the weighting matrix has N(N+1)/2 rows (78 at N = 12, 136 at N = 16) and T is about 213.",
             f"Search: {n_start} starting points with the bound on the noise variances and {n_u} without (function cd_min).",
             f"AP: Ahn and Perez (2010), most frequent estimate over {n} random splits (its share). The criteria can reach N/2 - 1 (the bound).", ""]
    rows = []
    rng = np.random.default_rng(2026120620)
    for N in range(5, 17):
        cols = FUT5 + ADD[:N - 5]
        d = mat(A, cols)
        T = len(d)
        if N <= cd_max_n:
            seq = cd_table(d, n_start, rng, n_u=n_u)
            print(f"N {N}: CD done, {time.time() - t0:.0f} s", flush=True)
            cd_est, cap = first_ok(seq), seq[-1][0]
            cd_txt = f"CD {cd_est} (cap {cap}; P at the estimate " + (f"{next(pv for v, s_, df, pv in seq if pv >= 0.05):.3f}" if not cd_est.startswith(">") else "none") + ")"
        else:
            seq, cd_est, cap, cd_txt = [], "", np.nan, "CD not computed"
        est, Js, P, Q = ap_j_m(d, n, np.random.default_rng(2026120621 + N))
        lines.append(f"   N {N:2d} (+{cols[-1] if N > 5 else 'GSS set':7s}) T {T}: {cd_txt} | AP bound {Q - 1}: "
                     + "  ".join(f"{c} {int(mode(est[c]))} ({(est[c] == mode(est[c])).mean():.2f})" for c in CRIT))
        rows.append({"design": "one panel", "N": N, "added": cols[-1] if N > 5 else "", "T": T, "CD_5pct": cd_est, "CD_cap": cap,
                     "CD_W": " ".join(f"{s_:.1f}" for v, s_, df, pv in seq), "CD_P": " ".join(f"{pv:.4f}" for v, s_, df, pv in seq),
                     "AP_bound": Q - 1, **{f"AP_{c}": int(mode(est[c])) for c in CRIT}, **{f"AP_{c}_share": float((est[c] == mode(est[c])).mean()) for c in CRIT}})
    lines += ["", "Two markets: group one = P futures (the five of GSS, then " + " ".join(FUT_ADD) + " one at a time); group two = five Treasury yields",
              "(" + " ".join(UST5) + "). The criteria can reach 4. cc: the first four canonical correlations.",
              "CD rank: the Cragg and Donald rank test of the cross-covariance matrix, first r0 not rejected at 5 percent."]
    for P_ in range(5, 12):
        ycols = FUT5 + FUT_ADD[:P_ - 5]
        d = mat(A, ycols + UST5)
        T = len(d)
        Y, Z = d[:, :P_], d[:, P_:]
        est, Js, P, Q = ap_j_r(Y, Z, n, np.random.default_rng(2026120640 + P_))
        rho = cancorr(Y, Z)
        seq = cd_sequence(Y, Z, np.random.default_rng(2026120660 + P_), n_start=20, both=True)
        pk = pick(seq, T)
        lines.append(f"   P {P_:2d} futures and 5 yields (N = {P_ + 5}) T {T}: " + "  ".join(f"{c} {int(mode(est[c]))} ({(est[c] == mode(est[c])).mean():.2f})" for c in CRIT)
                     + f" | CD rank {pk['seq 5%']} | cc " + fmt(rho, 4))
        rows.append({"design": "two markets", "N": P_ + 5, "added": ycols[-1] if P_ > 5 else "", "T": T, "AP_bound": min(P, Q) - 1,
                     **{f"AP_{c}": int(mode(est[c])) for c in CRIT}, **{f"AP_{c}_share": float((est[c] == mode(est[c])).mean()) for c in CRIT},
                     "CD_rank_5pct": pk["seq 5%"], "CD_rank_P": " ".join(f"{pv:.4f}" for r, s_, df, pv in seq)})
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "number_of_series.csv"), index=False)
    write("number_of_series.txt", lines)


# ------------------------------------------------------------------------------------------------ step 6
def sim_design():
    """The artificial panels are fitted to the ten series FUT5 + UST5 on Swanson's dates (series standardized):
    loadings of three factors from the first three principal components, noise variances from the rest, event sizes from the data."""
    st, _ = load()
    X = std(mat(st[st["swanson"]], SIM_COLS))
    C = np.cov(X.T)
    val, vec = np.linalg.eigh(C)
    val, vec = val[::-1], vec[:, ::-1]
    Lam = vec[:, :3] * np.sqrt(val[:3])
    psi = np.clip(np.diag(C - Lam @ Lam.T), 1e-4, None)
    sz = np.sqrt((X ** 2).mean(1))
    return {"Lam": Lam, "psi": psi, "sz": sz / np.sqrt((sz ** 2).mean()), "T": len(X), "shares": val / val.sum()}


def market_errors(rho, n1=5, n2=5):
    """Correlation matrix of the noise: rho^|i-j| between series i and j of the same market, zero across the two markets."""
    R1 = rho ** np.abs(np.subtract.outer(np.arange(n1), np.arange(n1)))
    R2 = rho ** np.abs(np.subtract.outer(np.arange(n2), np.arange(n2)))
    return np.block([[R1, np.zeros((n1, n2))], [np.zeros((n2, n1)), R2]])


SIM_STARTS = {0: (1, 0), 1: (3, 0), 2: (8, 4), 3: (8, 4), 4: (6, 3)}     # starting points (with the bound, without) for each m0 in the simulation


def sim_one(x, rng, n_orders=30):
    """All methods on one artificial panel x (T x 10, columns as SIM_COLS).
    cd: the test of the literature with the wider search; cd1: the same test with the first starting point only."""
    T = len(x)
    X8 = x[:, IDX8]
    prep = cd_prep(X8)
    pv, pv1, zero = [], [], []
    for m0 in range(5):
        if m0 == 4 and not (all(p < 0.05 for p in pv) or all(p < 0.05 for p in pv1)):
            break
        W, df, p, inf = cd_min(X8, m0, SIM_STARTS[m0][0], SIM_STARTS[m0][1], rng, prep, quick=True)
        pv.append(p)
        pv1.append(float(chi2.sf(inf["first"], df)))
        zero.append(inf["zero"])
    est = lambda q: next((i for i, p in enumerate(q) if p >= 0.05), len(q))
    out = {"cd": est(pv), "cd1": est(pv1), "cd_p2": pv[2], "cd_p3": pv[3], "cd1_p2": pv1[2], "cd1_p3": pv1[3], "zero2": zero[2], "zero3": zero[3]}
    X8s, xs = scaled(X8), scaled(x)                                 # the same panels with each event scaled
    for tag, res in [("ap1", count_m(X8, n_orders, 0, rng)), ("ap53", count_r(X8[:, :5], X8[:, 5:], n_orders, 0, rng)),
                     ("ap55", count_r(x[:, :5], x[:, 5:], n_orders, 0, rng)), ("ap1s", count_m(X8s, n_orders, 0, rng)),
                     ("ap53s", count_r(X8s[:, :5], X8s[:, 5:], n_orders, 0, rng)), ("ap55s", count_r(xs[:, :5], xs[:, 5:], n_orders, 0, rng))]:
        for crit in CRIT:
            out[f"{tag}_{crit}"] = mode(res[crit])
    return out


def sim_cell(args):
    """One cell of the simulation: (seed, T, c3, rho, sizes, n_panels, design). Returns a list of rows."""
    seed, T, c3, rho, sizes, n_panels, des = args
    rng = np.random.default_rng(seed)
    Lam = des["Lam"] * np.array([1.0, 1.0, c3])
    if c3 == 0:
        Lam = Lam[:, :2]
    A = np.linalg.cholesky(market_errors(rho))
    rows = []
    for b in range(n_panels):
        e = (rng.standard_normal((T, 10)) @ A.T) * np.sqrt(des["psi"])
        x = rng.standard_normal((T, Lam.shape[1])) @ Lam.T + e
        if sizes == "data":
            x = rng.choice(des["sz"], T)[:, None] * x
        rows.append({"T": T, "c3": c3, "rho": rho, "sizes": sizes, "panel": b, **sim_one(x, rng)})
    return rows


SIM_CELLS = ([("data", rho, c3) for rho in [0.0, 0.3, 0.6] for c3 in [0.0, 0.5, 1.0]] + [("data", 0.0, 0.25)]
             + [("equal", rho, c3) for rho in [0.0, 0.6] for c3 in [0.0, 1.0]])            # (sizes, rho, c3): 14 cells


def step_sim(n_panels=200, workers=2, Ts=(213,), tag="", cells=None):
    import multiprocessing as mp
    des = sim_design()
    cells = [(T, c3, rho, sizes) for T in Ts for sizes, rho, c3 in (cells or SIM_CELLS)]
    ss = np.random.SeedSequence(2026120630 + int(Ts[0]))
    chunk = max(1, n_panels // (2 * workers))
    tasks = []
    for cell, s in zip(cells, ss.spawn(len(cells))):
        left = n_panels
        for s2 in s.spawn(int(np.ceil(n_panels / chunk))):
            tasks.append((s2, cell[0], cell[1], cell[2], cell[3], min(chunk, left), des))
            left -= chunk
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"simulation_panels{tag}.csv")
    t0, rows = time.time(), []
    with mp.Pool(workers) as pool:
        for i, part in enumerate(pool.imap(sim_cell, tasks)):
            rows += part
            if (i + 1) % (2 * workers) == 0:
                pd.DataFrame(rows).to_csv(path, index=False)
                print(f"{i + 1} of {len(tasks)} tasks, {time.time() - t0:.0f} s", flush=True)
    pd.DataFrame(rows).to_csv(path, index=False)
    sim_report(tag)


def sim_report(tag=""):
    des = sim_design()
    df = pd.read_csv(os.path.join(OUT, f"simulation_panels{tag}.csv"))
    lines = ["ECN 593, step 6. Artificial panels with a known number of factors. Script: code/ecn593_checks.py sim.",
             "Ten series: " + " ".join(SIM_COLS) + ". The model is fitted to these series on Swanson's dates in USMPD (T = "
             + f"{des['T']}, series standardized):",
             "loadings of three factors from the first three principal components, noise variances from what is left.",
             "Shares of the first four principal components in the data: " + fmt(des["shares"], 4) + ".",
             "c3: the loadings of the third factor are multiplied by c3. c3 = 0: two factors. c3 = 1: the third factor as in the data.",
             "rho: the noise of series i and j of the same market has correlation rho^|i-j| (order: MP1 MP2 ED2 ED3 ED4, and 3M 2Y 5Y 10Y 30Y).",
             "The noise of the two markets is uncorrelated. rho = 0: the model of the literature holds (noise uncorrelated across series).",
             "sizes: 'equal' = all events alike; 'data' = each event is multiplied by an event size drawn from the data.",
             "Methods. CD: the test of the literature on Swanson's eight series, first m0 not rejected at 5 percent (m0 = 0, ..., 4), with the",
             "wider search of cd_min. CD1: the same test when the search uses the first starting point only (principal components).",
             "AP 4+4: Ahn and Perez on the same eight series, random splits into 4 and 4 (the criteria can reach 3).",
             "AP 5+3: the eight series split by market, five futures and three yields (the criteria can reach 2; seq can reach 3).",
             "AP 5+5: all ten series, five futures and five yields (the criteria can reach 4).",
             "AP estimates: the most frequent value over 30 random splits or orders; seq = sequential test at 0.05 sqrt(500/T).",
             "'scaled': the same AP estimates after each event is divided by the root mean square of its standardized values.",
             "Cells: share of panels with the true number of factors (mean estimate). 'rej 2', 'rej 3': share of panels in which",
             "the CD test rejects two and three factors at 5 percent. 'zero': share of panels with a noise variance at zero at the minimum",
             "for m0 = 2 and m0 = 3.", ""]
    out = []
    for (T, sizes, rho), g1 in df.groupby(["T", "sizes", "rho"], sort=False):
        lines.append(f"T = {T}, sizes: {sizes}, rho = {rho}  ({int(g1.groupby('c3').size().iloc[0])} panels in each row)")
        for c3, g in g1.groupby("c3"):
            true = 2 if c3 == 0 else 3
            cell = lambda col: f"{(g[col] == true).mean():.2f} ({g[col].mean():.2f})"
            lines.append(f"   c3 {c3:4.2f}, true number {true}")
            lines.append(f"      CD {cell('cd')}  rej 2 {(g['cd_p2'] < 0.05).mean():.2f}  rej 3 {(g['cd_p3'] < 0.05).mean():.2f}  zero {(g['zero2'] > 0).mean():.2f} {(g['zero3'] > 0).mean():.2f}"
                         f" | CD1 {cell('cd1')}  rej 2 {(g['cd1_p2'] < 0.05).mean():.2f}  rej 3 {(g['cd1_p3'] < 0.05).mean():.2f}")
            for t, name in [("ap1", "AP 4+4"), ("ap53", "AP 5+3"), ("ap55", "AP 5+5")]:
                lines.append(f"      {name}: " + "  ".join(f"{c} {cell(f'{t}_{c}')}" for c in CRIT) + " | scaled: " + "  ".join(f"{c} {cell(f'{t}s_{c}')}" for c in CRIT))
            row = {"T": T, "sizes": sizes, "rho": rho, "c3": c3, "true": true, "panels": len(g), "CD_rej_m0_2": (g["cd_p2"] < 0.05).mean(), "CD_rej_m0_3": (g["cd_p3"] < 0.05).mean(),
                   "CD1_rej_m0_2": (g["cd1_p2"] < 0.05).mean(), "CD1_rej_m0_3": (g["cd1_p3"] < 0.05).mean(), "zero_m0_2": (g["zero2"] > 0).mean(), "zero_m0_3": (g["zero3"] > 0).mean()}
            for col in ["cd", "cd1"] + [f"{t}{s}_{c}" for t in ["ap1", "ap53", "ap55"] for s in ["", "s"] for c in CRIT]:
                row[f"{col}_correct"] = (g[col] == true).mean()
                row[f"{col}_mean"] = g[col].mean()
                row[f"{col}_over"] = (g[col] > true).mean()
            out.append(row)
        lines.append("")
    pd.DataFrame(out).to_csv(os.path.join(OUT, f"simulation{tag}.csv"), index=False)
    write(f"simulation{tag}.txt", lines)


def step_splits_sim(n_panels=40):
    """Which artificial panels give the pattern of part (d) of step 4: two factors rejected when the Treasury yields are
    in both groups, not rejected when the three yields are in one group?"""
    des = sim_design()
    rng = np.random.default_rng(2026120650)
    T = des["T"]

    def errs(kind):
        R = market_errors(0.6)
        if kind == "none":
            return np.eye(10)
        if kind == "yields":
            R[:5, :5] = np.eye(5)
        return R

    designs = [("two factors, noise uncorrelated", 0.0, "none"),
               ("three factors, the third as in the data (it loads on futures and yields), noise uncorrelated", 1.0, "none"),
               ("two factors, noise of neighbouring Treasury yields correlated (0.6), futures noise uncorrelated", 0.0, "yields"),
               ("two factors, noise of neighbours correlated inside both markets (0.6)", 0.0, "both")]
    lines = ["ECN 593, addition to steps 4 and 6. The 70 splits of the eight series on artificial panels. Script: code/ecn593_checks.py splits.",
             f"Design of step 6 (ten series, T = {T}, event sizes from the data); the tests use Swanson's eight series, not scaled.",
             f"{n_panels} panels for each design. Cells: share of all tests (panels x splits x choices of regressors) that reject two factors",
             "at 5 percent, by the place of the three Treasury yields. In the data (step 4, part d): 0.00 when the three yields are in one",
             "group, 0.86 when they are in both groups.", ""]
    rows = []
    for name, c3, kind in designs:
        Lam = des["Lam"] * np.array([1.0, 1.0, c3])
        Lam = Lam[:, :2] if c3 == 0 else Lam
        A = np.linalg.cholesky(errs(kind))
        one, both, three_one, three_both = [], [], [], []
        for b in range(n_panels):
            e = (rng.standard_normal((T, 10)) @ A.T) * np.sqrt(des["psi"])
            x = rng.choice(des["sz"], T)[:, None] * (rng.standard_normal((T, Lam.shape[1])) @ Lam.T + e)
            df = all_splits(x[:, IDX8])
            g2, g3 = df[df["L"] == 2], df[df["L"] == 3]
            one.append((g2[g2["yields_in_one_group"]]["P"] < 0.05).mean())
            both.append((g2[~g2["yields_in_one_group"]]["P"] < 0.05).mean())
            three_one.append((g3[g3["yields_in_one_group"]]["P"] < 0.05).mean())
            three_both.append((g3[~g3["yields_in_one_group"]]["P"] < 0.05).mean())
        lines.append(f"   {name}:")
        lines.append(f"      two factors rejected: yields in one group {np.mean(one):.2f}, yields in both groups {np.mean(both):.2f}"
                     f" | three factors rejected: {np.mean(three_one):.2f}, {np.mean(three_both):.2f}"
                     f" | panels with a gap as in the data (at most 0.05 against at least 0.80): {np.mean((np.array(one) <= 0.05) & (np.array(both) >= 0.80)):.2f}")
        rows.append({"design": name, "panels": n_panels, "rej2_yields_one_group": np.mean(one), "rej2_yields_both_groups": np.mean(both),
                     "rej3_yields_one_group": np.mean(three_one), "rej3_yields_both_groups": np.mean(three_both),
                     "share_panels_like_data": np.mean((np.array(one) <= 0.05) & (np.array(both) >= 0.80))})
    os.makedirs(OUT, exist_ok=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "splits_simulation.csv"), index=False)
    write("splits_simulation.txt", lines)


# ------------------------------------------------------------------------------------------------ figure
def step_figure(save=True, name="fig_number_of_series.png"):
    """Figure for step 5: the estimated number of factors against the number of series. Reads number_of_series.csv.
    Methods:
    1. Sample: Swanson's 213 dates in USMPD (Feb 1994 to June 2019), series not scaled.
    2. One panel: the five futures of GSS (2005), then one series added at a time up to 16 series.
    3. Test of the literature (Cragg and Donald): first number of factors not rejected at 5 percent, up to 12 series.
    4. Ahn and Perez (2010): most frequent estimate over 300 random splits, sequential test and BIC2.
    5. Two markets: P futures against five Treasury yields, 300 random orders; rank test of Cragg and Donald at 5 percent.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    d = pd.read_csv(os.path.join(OUT, "number_of_series.csv"))
    one, two = d[d["design"] == "one panel"], d[d["design"] == "two markets"]
    blue, orange, grey = "#1f4e9c", "#c8641b", "#8a8a8a"
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True, gridspec_kw={"width_ratios": [12, 7], "wspace": 0.12})
    ax = axes[0]
    ax.step(one["N"], one["AP_bound"], where="mid", color=grey, lw=1.0, ls="--", label="largest value the criteria of Ahn and Perez can find")
    cd = one[one["CD_5pct"].notna() & (one["CD_5pct"].astype(str) != "")]
    val = np.array([float(str(v).replace(">", "")) + (1 if str(v).startswith(">") else 0) for v in cd["CD_5pct"]])
    over = np.array([str(v).startswith(">") for v in cd["CD_5pct"]])
    ax.plot(cd["N"], val, color=orange, lw=1.4, zorder=3)
    ax.plot(cd["N"][~over], val[~over], "D", color=orange, ms=5, zorder=4, label="Cragg and Donald test, 5 percent")
    if over.any():
        ax.plot(cd["N"][over], val[over], "D", mfc="white", mec=orange, ms=5, zorder=4, label="the same: every testable value rejected")
    ax.plot(one["N"], one["AP_seq"], "-o", color=blue, lw=1.4, ms=4.5, zorder=5, label="Ahn and Perez, sequential test")
    ax.plot(one["N"], one["AP_bic2"], "s", mfc="white", mec=blue, ms=5.5, zorder=2, label="Ahn and Perez, BIC2")
    ax.set_xlabel("Number of series in the panel")
    ax.set_ylabel("Estimated number of factors")
    ax.set_title("One panel: more series, more factors")
    ax.set_xticks(range(5, 17))
    fig.legend(*ax.get_legend_handles_labels(), loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    ax = axes[1]
    ax.plot(two["N"] - 5, two["CD_rank_5pct"], "-D", color=orange, lw=1.4, ms=5, zorder=3)
    ax.plot(two["N"] - 5, two["AP_seq"], "-o", color=blue, lw=1.4, ms=4.5, zorder=5)
    ax.plot(two["N"] - 5, two["AP_bic2"], "s", mfc="white", mec=blue, ms=5.5, zorder=2)
    ax.set_xlabel("Number of futures (against five Treasury yields)")
    ax.set_title("Two markets: two or three factors")
    ax.set_xticks(range(5, 12))
    top = np.nanmax([val.max(), one["AP_bound"].max(), one["AP_seq"].max()])
    for a in axes:
        a.set_ylim(-0.45, top + 0.45)
        a.set_yticks(range(0, int(top) + 1))
        a.margins(x=0.05)
    if save:
        fig.savefig(os.path.join(OUT, name), dpi=300, bbox_inches="tight")
    return fig


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    steps = {"panel": step_panel, "cd": step_cd, "search": step_search, "ap": step_ap, "series": step_series, "sim": step_sim,
             "splits": step_splits_sim, "figure": lambda: step_figure(name="fig_number_of_series_plain.png")}
    for name in (list(steps) if part == "all" else [part]):
        steps[name]()
