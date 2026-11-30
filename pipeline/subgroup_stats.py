"""Статистика сравнения подгрупп (общая для любой выборки): линейная модель с ковариатами, AUC, перестановочный тест
модели, критерий Йонкхира–Терпстры, вложенная кросс-валидация с перестановочным тестом. Те же функции и параметры,
что в клиническом анализе s107 (s107_clinical/run_clinical_v3.py).
Параметры — словарь P (можно менять перед вызовом: P.update(...))."""
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy import stats
from sklearn.cross_decomposition import PLSRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.model_selection import StratifiedKFold

from . import config as C

P = dict(seed=C.SEED, fdr=0.05, auc_bootstrap=2000, jt_permutations=10000, cv_folds=5, cv_repeats=20, inner_folds=5,
         panel_k_grid=[3, 5, 10, 20], plsda_comp_grid=[1, 2, 3], n_perm=1000,
         pool_max_abs_rho_index=C.PANEL_MAX_ABS_RHO_CONTAM, model_permutations=10000)


def perm_ols(L, meta, case, ref, covariates, n_perm, rng, extra=None):
    """Перестановочный p коэффициента подгруппы: метки переставляются, модель пересчитывается; статистика |t|."""
    D, _ = design(meta, case, ref, covariates, extra)
    Y = L.loc[D.index].to_numpy()
    g = D.group.to_numpy()
    Xc = D.drop(columns="group").to_numpy()
    n = len(D)

    def tstat(gv):
        X = np.column_stack([np.ones(n), gv, Xc])
        XtX = np.linalg.pinv(X.T @ X)
        b = XtX @ X.T @ Y
        r = Y - X @ b
        se = np.sqrt((r ** 2).sum(0) / (n - X.shape[1]) * XtX[1, 1])
        return np.abs(b[1] / se)
    t0 = tstat(g)
    cnt = np.zeros(Y.shape[1])
    for _ in range(n_perm):
        cnt += tstat(rng.permutation(g)) >= t0 - 1e-12
    return pd.Series((cnt + 1) / (n_perm + 1), index=L.columns)


def bh(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    m = ~np.isnan(p)
    if m.sum():
        pv = p[m]
        o = np.argsort(pv)
        q = pv[o] * m.sum() / np.arange(1, m.sum() + 1)
        q = np.minimum.accumulate(q[::-1])[::-1]
        r = np.empty_like(q)
        r[o] = np.minimum(q, 1)
        out[m] = r
    return out


def design(meta, case, ref, covariates, extra=None):
    idx = list(case) + list(ref)
    D = pd.DataFrame({"group": [1.0] * len(case) + [0.0] * len(ref)}, index=idx)
    for c in covariates:
        D[c] = meta.loc[idx, "sex"].map({"M": 1.0, "F": 0.0}) if c == "sex" else meta.loc[idx, c].astype(float)
    if extra is not None:
        D = D.join(extra)
    D = D.dropna()
    used = [c for c in D.columns[1:] if D[c].std() > 0]
    return D[["group"] + used], used


def ols(L, meta, case, ref, covariates, extra=None):
    """log2 ~ группа + ковариаты (полные случаи); коэффициент группы (log2FC) с 95 % ДИ, p."""
    D, used = design(meta, case, ref, covariates, extra)
    X = np.column_stack([np.ones(len(D)), D.to_numpy()])
    y = L.loc[D.index].to_numpy()
    XtX = np.linalg.pinv(X.T @ X)
    beta = XtX @ X.T @ y
    res = y - X @ beta
    dof = len(D) - X.shape[1]
    se = np.sqrt((res ** 2).sum(0) / dof * XtX[1, 1])
    t = stats.t.ppf(0.975, dof)
    p = 2 * stats.t.sf(np.abs(beta[1] / se), dof)
    n1 = int(D.group.sum())
    return pd.DataFrame({"log2FC": beta[1], "CI_low": beta[1] - t * se, "CI_high": beta[1] + t * se, "p": p,
                         "n_case": n1, "n_ref": len(D) - n1}, index=L.columns), used


def auc_ci(x_case, x_ref, rng, n_boot):
    """AUC = P(значение в группе case > значения в группе ref) по log2 без поправок; 95 % ДИ — стратифицированный бутстрэп."""
    y = np.r_[np.ones(len(x_case)), np.zeros(len(x_ref))]
    s = np.r_[x_case, x_ref]
    a = roc_auc_score(y, s)
    i1, i0 = np.arange(len(x_case)), np.arange(len(x_case), len(s))
    b = []
    for _ in range(n_boot):
        i = np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]
        b.append(roc_auc_score(y[i], s[i]))
    return a, np.percentile(b, 2.5), np.percentile(b, 97.5)


def auc_fast(L, case, ref):
    """AUC для всех столбцов сразу (через ранги, = Манн–Уитни U / n1n0)."""
    A = L.loc[list(case) + list(ref)].rank().to_numpy()
    n1, n0 = len(case), len(ref)
    return pd.Series((A[:n1].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0), index=L.columns)


def jonckheere(groups, rng, n_perm, n_boot=0):
    """Критерий Йонкхира–Терпстры для упорядоченных групп (возрастающий тренд); p двусторонний —
    асимптотический (с поправкой на связи) и перестановочный. Мера эффекта — доля согласованных пар
    JT / Σ n_i·n_j (0,5 — нет тренда, 1 — все пары по возрастанию) с 95 % ДИ (бутстрэп внутри групп)."""
    def jt_stat(gs):
        s = 0.0
        for i in range(len(gs)):
            for j in range(i + 1, len(gs)):
                d = gs[j][None, :] - gs[i][:, None]
                s += (d > 0).sum() + 0.5 * (d == 0).sum()
        return s
    gs = [np.asarray(g, float) for g in groups]
    J = jt_stat(gs)
    n = np.array([len(g) for g in gs])
    N = n.sum()
    allv = np.concatenate(gs)
    _, t = np.unique(allv, return_counts=True)
    mean = (N ** 2 - (n ** 2).sum()) / 4
    var = (N * (N - 1) * (2 * N + 5) - (n * (n - 1) * (2 * n + 5)).sum() - (t * (t - 1) * (2 * t + 5)).sum()) / 72 \
        + ((n * (n - 1) * (n - 2)).sum() * (t * (t - 1) * (t - 2)).sum()) / (36 * N * (N - 1) * (N - 2)) \
        + ((n * (n - 1)).sum() * (t * (t - 1)).sum()) / (8 * N * (N - 1))
    z = (J - mean) / np.sqrt(var)
    cuts = np.cumsum(n)[:-1]
    null = np.array([jt_stat(np.split(rng.permutation(allv), cuts)) for _ in range(n_perm)])
    p_perm = (np.sum(np.abs(null - mean) >= abs(J - mean)) + 1) / (n_perm + 1)
    pairs = sum(n[i] * n[j] for i in range(len(n)) for j in range(i + 1, len(n)))
    boot = [jt_stat([g[rng.randint(0, len(g), len(g))] for g in gs]) / pairs for _ in range(n_boot)]
    lo, hi = (np.percentile(boot, 2.5), np.percentile(boot, 97.5)) if n_boot else (np.nan, np.nan)
    return dict(JT=J, z=z, p_asymptotic=2 * stats.norm.sf(abs(z)), p_permutation=p_perm,
                concordance=J / pairs, concordance_CI95_low=lo, concordance_CI95_high=hi)


# ---------------------------------------------------------------- классификация S1 (вложенная CV)
def _fit_predict(Xtr, ytr, Xte, method, k, order=None):
    if method == "panel":
        if order is None:                     # ранжирование по Манн–Уитни на обучающих пробах
            order = np.argsort(stats.mannwhitneyu(Xtr[ytr == 1], Xtr[ytr == 0], axis=0).pvalue, kind="stable")
        sel = order[:k]
        mu, sd = Xtr[:, sel].mean(0), Xtr[:, sel].std(0) + 1e-9
        m = LogisticRegression(C=1.0, max_iter=2000).fit((Xtr[:, sel] - mu) / sd, ytr)
        return m.predict_proba((Xte[:, sel] - mu) / sd)[:, 1], sel
    if method == "plsda":
        mu, sd = Xtr.mean(0), np.sqrt(Xtr.std(0, ddof=1))
        sd[sd == 0] = 1
        m = PLSRegression(k, scale=False).fit((Xtr - mu) / sd, ytr)
        return m.predict((Xte - mu) / sd).ravel(), []
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9           # covariate: логистическая регрессия на всех столбцах
    m = LogisticRegression(C=1.0, max_iter=2000).fit((Xtr - mu) / sd, ytr)
    return m.predict_proba((Xte - mu) / sd)[:, 1], []


def _inner_choice(Xtr, ytr, method, grid, seed):
    if len(grid) == 1:
        return grid[0]
    skf = StratifiedKFold(P["inner_folds"], shuffle=True, random_state=seed)
    folds = list(skf.split(Xtr, ytr))
    orders = [np.argsort(stats.mannwhitneyu(Xtr[a][ytr[a] == 1], Xtr[a][ytr[a] == 0], axis=0).pvalue, kind="stable")
              if method == "panel" else None for a, _ in folds]      # один раз на блок для всех k
    best, best_auc = grid[0], -1
    for k in grid:
        pred = np.zeros(len(ytr))
        for (a, b), o in zip(folds, orders):
            pred[b], _ = _fit_predict(Xtr[a], ytr[a], Xtr[b], method, k, o)
        auc = roc_auc_score(ytr, pred)
        if auc > best_auc + 1e-12:
            best, best_auc = k, auc
    return best


def nested_cv(X, y, method, seed):
    """Внешняя CV 5 × 20; внутри каждого обучающего блока — внутренняя 5-fold CV для выбора размера панели
    (method = panel) или числа компонент (plsda); отбор признаков — только на обучающих пробах."""
    grid = P["panel_k_grid"] if method == "panel" else P["plsda_comp_grid"] if method == "plsda" else [0]
    rng = np.random.RandomState(seed)
    aucs, tprs, chosen, ks = [], [], [], []
    fpr_grid = np.linspace(0, 1, 101)
    for _ in range(P["cv_repeats"]):
        skf = StratifiedKFold(P["cv_folds"], shuffle=True, random_state=rng.randint(1e9))
        pred = np.zeros(len(y))
        for tr, te in skf.split(X, y):
            k = _inner_choice(X[tr], y[tr], method, grid, rng.randint(1e9))
            pred[te], sel = _fit_predict(X[tr], y[tr], X[te], method, k)
            chosen.extend(sel)
            ks.append(k)
        aucs.append(roc_auc_score(y, pred))
        f, t, _ = roc_curve(y, pred)
        tprs.append(np.interp(fpr_grid, f, t))
    return np.array(aucs), np.array(tprs), chosen, ks


def _perm_one(X, y, method, seed):
    rng = np.random.RandomState(seed)
    yp = rng.permutation(y)
    aucs, *_ = nested_cv(X, yp, method, rng.randint(1e9))
    return aucs.mean()


def perm_test(X, y, method, observed, seed, n_perm):
    seeds = np.random.RandomState(seed).randint(1e9, size=n_perm)
    null = np.array(Parallel(n_jobs=-1)(delayed(_perm_one)(X, y, method, s) for s in seeds))
    return (np.sum(null >= observed) + 1) / (n_perm + 1), null
