"""Incremental propensity score effect curve (Kennedy 2019, cross-fitted DML) and SNMM g-estimation, SWAN.
Usage: python swan_ipsi_snmm.py clean.csv [--all]     (default: drop women whose visit-7 LDL-C was carried forward)"""
import sys
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.ensemble import HistGradientBoostingRegressor as HGB
from sklearn.linear_model import LogisticRegressionCV
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt


T, K = 7, 5
reg = lambda: HGB(max_iter=100, learning_rate=0.05, max_depth=3, min_samples_leaf=20)    # outcome regressions
clf = lambda: make_pipeline(StandardScaler(), LogisticRegressionCV(cv=3, scoring="neg_log_loss", max_iter=2000))  # propensity scores


def cf(make, X, y, folds, Xs=None, mask=None):
    """Cross-fitted predictions at each matrix in Xs (default X); each fit uses only training rows with mask."""
    Xs = [X] if Xs is None else Xs
    mask = np.ones(len(y), bool) if mask is None else mask
    out = [np.zeros(len(y)) for _ in Xs]
    for tr, va in folds:
        tr = tr[mask[tr]]
        m = make().fit(X[tr], y[tr])
        pred = (lambda A: m.predict_proba(A)[:, 1]) if hasattr(m, "predict_proba") else m.predict
        for o, A in zip(out, Xs):
            o[va] = pred(A[va])
    return out


def load(path, cc=True):
    d = pd.read_csv(path)
    if cc:
        d = d[d.C_LDLRESU7 == 0].reset_index(drop=True)
    n = len(d)
    # absorbing treatment: Z[:, t] = 1 from the first visit with reported use; Z[:, 0] = 0
    Z = np.c_[np.zeros(n), np.maximum.accumulate(d[[f"MHT{t}" for t in range(1, T + 1)]].to_numpy(float), axis=1)]
    tv = ["DIABETE", "PHYSACT", "HEIGHT", "WEIGHT", "STATUS", "SMOKERE", "HOTFLAS", "DRNKBEE", "INSULIN", "CHOLST1"]
    base = d[["AGE", "DEGREE", "LDLRESU0"] + [c for c in d if c.startswith("RACE")]].to_numpy(float)
    F, W = {}, {}
    for t in range(1, T + 1):
        s, ldl = d[f"STATUS{t-1}"], f"LDLRESU{1 if t == 3 else t-1}"   # visit-2 LDL-C is not measured (carried forward)
        F[t] = np.c_[base, d[[f"{v}{t-1}" for v in tv]], d[ldl], Z[:, t - 1]]                       # history summary before Z_t
        V = np.c_[d.AGE + t - 1 - 50, s == 3, s.isin([1, 2]), s.isin([0, 5, 6, 7])].astype(float)   # effect modifiers V_{t-1}
        W[t] = np.c_[np.ones(n), np.full(n, T - t), V]                                              # w_t = (1, d_t, V_{t-1})
    return d, F, W, Z, d.LDLRESU7.to_numpy(float)


def propensity(F, Z, folds):
    """Cross-fitted pi_t among women not yet initiated; pi_t = 1 once initiated."""
    return {t: np.where(Z[:, t - 1] == 1, 1.0, cf(clf, F[t], Z[:, t], folds, mask=Z[:, t - 1] == 0)[0])
            for t in range(1, T + 1)}


def ipsi_one(delta, F, Z, Y, pi, folds):
    """Uncentered efficient-influence-function values at increment delta (their mean is psi_hat(delta)).
    phi = V_1 + sum_t W_t (V_{t+1} - m_t) + sum_t W_{t-1} dV_t/dpi_t (Z_t - pi_t),  V_t = q_t m_t(.,1) + (1-q_t) m_t(.,0)"""
    n = len(Y)
    D = {t: delta * pi[t] + 1 - pi[t] for t in pi}
    Wt = np.cumprod([delta ** Z[:, t] / D[t] for t in range(1, T + 1)], axis=0)      # Wt[t-1] = prod_{s<=t} likelihood ratio
    V, phi = Y.copy(), 0.0
    for t in range(T, 0, -1):
        X = np.c_[F[t], Z[:, t]]
        m, m1, m0 = cf(reg, X, V, folds, [X, np.c_[F[t], np.ones(n)], np.c_[F[t], np.zeros(n)]])
        phi = phi + Wt[t - 1] * (V - m) + (Wt[t - 2] if t > 1 else 1.0) * delta * (m1 - m0) / D[t] ** 2 * (Z[:, t] - pi[t])
        V = (delta * pi[t] * m1 + (1 - pi[t]) * m0) / D[t]
    return V + phi


def ipsi_curve(Phi, deltas, B=2000, seed=0):
    """Pointwise (influence function) and uniform (multiplier bootstrap) 95% bands."""
    n = len(Phi)
    psi, sd = Phi.mean(0), Phi.std(0, ddof=1)
    xi = np.random.default_rng(seed).standard_normal((B, n))
    c = np.quantile(np.abs(xi @ ((Phi - psi) / sd)).max(1) / np.sqrt(n), 0.95)
    se = sd / np.sqrt(n)
    return pd.DataFrame(dict(delta=deltas, psi=psi, se=se, lo=psi - 1.96 * se, hi=psi + 1.96 * se,
                             ulo=psi - c * se, uhi=psi + c * se))


def snmm(F, W, Z, Y, pi, folds):
    """Doubly robust g-estimation of psi in gamma_t = Z_t w_t' psi; cluster-robust (by woman) sandwich variance."""
    n, p = len(Y), W[1].shape[1]
    S = Z[:, 1:].argmax(1) + 1                                  # first initiation visit (valid only if ever initiated)
    ever = Z[:, T] == 1
    Q = np.zeros((n, p))
    for t in range(1, T + 1):
        Q[ever & (S == t)] = W[t][ever & (S == t)]              # Q = w_S for initiators, 0 for never-initiators
    A, b, parts = 0.0, 0.0, []
    for t in range(1, T + 1):
        a = Z[:, t - 1] == 0                                    # at risk of initiating at t
        G = ((Z[:, t] - pi[t]) * a)[:, None] * W[t]
        dY = Y - cf(reg, F[t], Y, folds, mask=a)[0]
        dQ = Q - np.column_stack([cf(reg, F[t], Q[:, k], folds, mask=a)[0] for k in range(p)])
        A, b = A + G.T @ dQ, b + G.T @ dY
        parts.append((G, dY, dQ))
    psi = np.linalg.solve(A, b)
    eps = sum(G * (dY - dQ @ psi)[:, None] for G, dY, dQ in parts)   # per-woman estimating function
    Ai = np.linalg.inv(A)
    return psi, Ai @ (eps.T @ eps) @ Ai.T, Q[ever]


def contrast(c, psi, cov):
    return float(c @ psi), float(np.sqrt(c @ cov @ c))
  
  
def plot_ps(pi, Z, path="propensity_hist.png"):
    """Cross-fitted pi_t among women not yet initiated, by whether they initiate in interval t."""
    fig, ax = plt.subplots(2, 4, figsize=(14, 6), sharex=True); ax = ax.ravel()
    bins = np.linspace(0, .5, 41)
    for t in range(1, T + 1):
        a = Z[:, t - 1] == 0
        for z, lab in [(0, "does not initiate"), (1, "initiates")]:
            ax[t - 1].hist(pi[t][a & (Z[:, t] == z)], bins, alpha=.6, label=f"{lab} (n={(a & (Z[:, t] == z)).sum()})")
        ax[t - 1].set(title=f"Visit {t}", xlabel=r"$\hat\pi_t$", xlim=(0, .5)); ax[t - 1].legend(fontsize=7)
    ax[-1].axis("off"); fig.tight_layout(); fig.savefig(path, dpi=200)
    
    
if __name__ == "__main__":
    d, F, W, Z, Y = load(sys.argv[1], cc="--all" not in sys.argv)
    folds = list(KFold(K, shuffle=True, random_state=1).split(Y))
    pi = propensity(F, Z, folds)
    plot_ps(pi, Z)
    for t in range(1, T + 1):
        a = Z[:, t - 1] == 0; print(t, f"min {pi[t][a].min():.3f} max {pi[t][a].max():.3f}")
    deltas = np.exp(np.linspace(np.log(0.5), np.log(2), 100))
    Phi = np.column_stack(Parallel(n_jobs=-1)(delayed(ipsi_one)(dl, F, Z, Y, pi, folds) for dl in deltas))
    diff = Phi[:, -1] - Phi[:, 0]
    est = diff.mean(); se = diff.std(ddof=1)/np.sqrt(len(diff))
    print(est, se)
    curve = ipsi_curve(Phi, deltas)
    curve.to_csv("ipsi_curve.csv", index=False)
    print(f"n = {len(Y)}\nIncremental effect curve (mean LDL-C at visit 7):")
    print(curve.iloc[[0, 24, 49, 74, 99]].round(2).to_string(index=False))

    psi, cov, Qe = snmm(F, W, Z, Y, pi, folds)
    names = ["const (d=0, age 50, early peri)", "per year since initiation (d)", "age - 50", "late peri", "post", "other status"]
    print("\nSNMM blip coefficients:")
    for nm, v, s in zip(names, psi, np.sqrt(np.diag(cov))):
        print(f"  {nm:34s}{v:8.2f}  (se {s:.2f})")
    c = Qe.mean(0)                                              # average w among initiators
    for nm, cc_ in {"avg effect among initiators": c, "effect at d=3": c * [1, 0, 1, 1, 1, 1] + [0, 3, 0, 0, 0, 0],
                    "effect at d=4": c * [1, 0, 1, 1, 1, 1] + [0, 4, 0, 0, 0, 0]}.items():
        e, s = contrast(cc_, psi, cov)
        print(f"  {nm:34s}{e:8.2f}  (95% CI {e - 1.96 * s:.2f}, {e + 1.96 * s:.2f})")
