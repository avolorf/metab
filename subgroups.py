#!/usr/bin/env python3
"""Сравнение подгрупп внутри выборки (любой) — те же пункты, что в клиническом анализе этапа 1 (s107_clinical):

  1. описание подгрупп (n, пол, возраст);
  2. ненаправленное сравнение каждой пары подгрупп: модель log2 ~ подгруппа + пол + возраст + индекс, поправка BH,
     AUC; при малой группе — перестановочный тест модели; то же только у мужчин;
  3. устойчивость: p без 1, 2 и 3 крайних проб группы-случая; повтор без 3 проб с наиболее нетипичным профилем;
     обнаружение соединений с q < 0,05 по подгруппам;
  4. «вулканы»;
  5. избранные соединения (например, стероидные глюкурониды) и оценка по списку соединений (например, пептидная):
     модели, тренды (критерий Йонкхира–Терпстры), чувствительность к модели возраста;
  6. классификация (вложенная кросс-валидация, перестановочный тест) для указанных сравнений.

Все настройки — в одном файле JSON (пример: datasets/ПРИМЕР_subgroups.json).

    METAB_SETTINGS=datasets/ИМЯ.json python subgroups.py --config datasets/ИМЯ_subgroups.json
    METAB_DATASET=s107 python subgroups.py --config datasets/ПРИМЕР_subgroups.json        # для выборки s107
Результат: <OUT>/subgroups/ (таблицы CSV, книга Подгруппы.xlsx, рисунки TIFF/PDF/CSV).
"""
import argparse
import json
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pipeline import config as C, features
from pipeline import figs_ru as F
from pipeline import subgroup_stats as S


def rcs_basis(x, knots):
    k1, k2, k3 = knots
    pos = lambda v: np.clip(v, 0, None) ** 3
    return (pos(x - k1) - pos(x - k2) * (k3 - k1) / (k3 - k2) + pos(x - k3) * (k2 - k1) / (k3 - k2)) / (k3 - k1) ** 2


def load(cfg):
    T = Path(C.OUT) / "tables"
    Lf = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    info = Lf[["rt_min", "mz", "annotation", "annotation_conf"]].copy()
    L = Lf.drop(columns=info.columns).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    meta["study"] = meta.study.astype(bool)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    study = meta.index[meta.study]
    reps = [f for f in ft.index[ft.is_representative.fillna(False).astype(bool)] if f in L.columns]
    ana = list(study) + [i for i in meta.index[meta.kind == "QC"] if i in L.index]
    imp_any = ft.loc[L.columns, [c for c in ft.columns if c.startswith("imputed_")]].fillna(0).sum(axis=1) > 0
    det = (~((L.loc[ana] == L.loc[ana].min()) & imp_any)).loc[study]
    clin = pd.read_csv(cfg["clinical_file"], dtype=str) if cfg["clinical_file"].endswith(".csv") else \
        pd.read_excel(cfg["clinical_file"], dtype=str)
    sc = cfg.get("sample_column", "sample")
    clin = clin.set_index(clin[sc].astype(str).str.strip())
    miss = [s for s in study if meta.loc[s, "group"] == cfg["within_group"] and s not in clin.index]
    if miss:
        print(f"ВНИМАНИЕ: нет в клиническом файле {len(miss)} проб группы {cfg['within_group']}: {', '.join(miss[:20])}")
    return L.loc[study], meta.loc[study], info, ft, reps, det, clin


def sets_for(meta, clin, cfg, col, values, men=False):
    """Пробы с указанными значениями столбца; значение "Control" (или имя группы основного анализа) — вся группа."""
    out = []
    for v in values:
        if v in set(meta.group):
            ids = list(meta.index[meta.group == v])
        else:
            ids = [s for s in meta.index[meta.group == cfg["within_group"]] if s in clin.index and str(clin.loc[s, col]).strip() == v]
        out += ids
    if men:
        out = [s for s in out if meta.loc[s, "sex"] == "M"]
    return list(dict.fromkeys(out))


def variants(meta, clin, cfg):
    cov = cfg.get("covariates", C.COVARIATES)
    v = []
    for cp in cfg["comparisons"]:
        case = sets_for(meta, clin, cfg, cp["column"], cp["case"])
        ref = sets_for(meta, clin, cfg, cp["column"], cp["ref"])
        v.append(dict(name=cp["name"], label=cp.get("label", cp["name"]), case=case, ref=ref, cov=cov, base=cp["name"],
                      exploratory=cp.get("exploratory", False)))
        if cfg.get("men_only_variants", True):
            v.append(dict(name=cp["name"] + "_men", label=cp.get("label", cp["name"]) + ", только мужчины",
                          case=[s for s in case if meta.loc[s, "sex"] == "M"], ref=[s for s in ref if meta.loc[s, "sex"] == "M"],
                          cov=[c for c in cov if c != "sex"], base=cp["name"], exploratory=cp.get("exploratory", False)))
    return v


def age_models(meta, idx, cov):
    age = meta.loc[idx, "age"].astype(float)
    knots = np.percentile(age, [10, 50, 90])
    spl = pd.DataFrame({"age": age, "age_rcs": rcs_basis(age.to_numpy(), knots)}, index=idx)
    cats = pd.cut(age, [0, 59, 69, 79, 200], labels=["<60", "60–69", "70–79", "≥80"])
    dm = pd.get_dummies(cats, prefix="age", drop_first=True, dtype=float)
    dm = dm.loc[:, dm.sum() > 0]
    base = [c for c in cov if c != "age"]
    kn = "/".join(f"{k:.0f}" for k in knots)
    return [("основной", "возраст линейно", cov, None), ("чувствительность", f"возраст — сплайн (узлы {kn} лет)", base, spl),
            ("чувствительность", "без поправки на возраст", base, None),
            ("чувствительность", "возраст — категории <60, 60–69, 70–79, ≥80", base, dm)]


def volcano(r, path, title):
    plt.rcParams.update(F.RC)
    fig, ax = plt.subplots(figsize=(8 / 2.54, 7 / 2.54))
    sig = r.q < 0.05
    ax.scatter(r.log2FC[~sig], -np.log10(r.p[~sig]), s=4, c="#bdbdbd", lw=0, rasterized=True)
    ax.scatter(r.log2FC[sig], -np.log10(r.p[sig]), s=8, c="#d94801", lw=0)
    ax.axvline(0, color="k", lw=0.5)
    ax.axhline(-np.log10(0.05), color="k", lw=0.4, ls=":")
    ax.set_xlabel("log$_2$FC (модель с поправками)")
    ax.set_ylabel("−log$_{10}$ p")
    ax.set_title(f"{title}\nq < 0,05: {int(sig.sum())}; мин. q = {F.fmt_q(r.q.min())}", loc="left", fontsize=7)
    F.comma_axis(ax, x=True)
    F.save(fig, path)
    r[["log2FC", "p", "q"]].to_csv(f"{path}.csv", encoding="utf-8-sig", sep=";", decimal=",")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True)
    ap.add_argument("--n-perm", type=int, default=None, help="перестановок классификации (по умолчанию — из файла настроек)")
    a = ap.parse_args()
    cfg = json.load(open(a.config, encoding="utf-8"))
    S.P.update(n_perm=a.n_perm or cfg.get("n_perm_classification", 1000), model_permutations=cfg.get("model_permutations", 10000))
    out = Path(C.OUT) / "subgroups"
    figd = out / "рисунки"
    figd.mkdir(parents=True, exist_ok=True)
    L, meta, info, ft, reps, det, clin = load(cfg)
    names = ft.display_name.reindex(L.columns).fillna(pd.Series(L.columns, index=L.columns))
    excl = set()
    if cfg.get("exclude_annotation_regex"):
        rx = re.compile(cfg["exclude_annotation_regex"], re.I)
        comp = ft.compound
        hit = {comp[f] for f in ft.index if f in info.index and rx.search(str(info.loc[f, "annotation"]))}
        excl = {f for f in reps if comp[f] in hit}
        print(f"Исключено из ненаправленного сравнения по аннотации: {len(excl)} соединений")
    LB = L[[f for f in reps if f not in excl]]
    V = variants(meta, clin, cfg)
    rng = np.random.RandomState(S.P["seed"])
    sheets = {}

    # 1. описание
    rows = []
    for v in V:
        for side in ("case", "ref"):
            ids = v[side]
            rows.append({"сравнение": v["name"], "сторона": "случай" if side == "case" else "сравнение", "n": len(ids),
                         "мужчины": int((meta.loc[ids, "sex"] == "M").sum()), "возраст, среднее": meta.loc[ids, "age"].mean(),
                         "возраст, SD": meta.loc[ids, "age"].std(), "возраст, медиана": meta.loc[ids, "age"].median()})
    sheets["Описание"] = pd.DataFrame(rows)

    # 2–4. ненаправленное сравнение, устойчивость, вулканы
    summ, robust = [], []
    small = cfg.get("permutation_if_case_below", 15)
    for k, v in enumerate(V):
        if min(len(v["case"]), len(v["ref"])) < 3:
            summ.append({"сравнение": v["name"], "n случай": len(v["case"]), "n сравнение": len(v["ref"]), "примечание": "< 3 проб"})
            continue
        r, used = S.ols(LB, meta, v["case"], v["ref"], v["cov"])
        r["q"] = S.bh(r.p.to_numpy())
        r["AUC"] = S.auc_fast(LB, v["case"], v["ref"])
        perm = len(v["case"]) < small or len(v["ref"]) < small
        if perm:
            r["p_permutation"] = S.perm_ols(LB, meta, v["case"], v["ref"], v["cov"], S.P["model_permutations"],
                                            np.random.RandomState(S.P["seed"] + 4 + k))
        r.insert(0, "name", names.reindex(r.index).to_numpy())
        r.insert(1, "mz", info.loc[r.index, "mz"].to_numpy())
        r.insert(2, "rt_min", info.loc[r.index, "rt_min"].to_numpy())
        r = r.sort_values("p")
        r.to_csv(out / f"{v['name']}_все_соединения.csv", encoding="utf-8-sig", index_label="compound")
        sig = r.index[r.q < 0.05]
        row = {"сравнение": v["name"], "описание": v["label"], "ковариаты": "+".join(used), "n случай": len(v["case"]),
               "n сравнение": len(v["ref"]), "соединений": len(r), "q < 0,05": len(sig), "p < 0,05": int((r.p < 0.05).sum()),
               "мин. q": r.q.min(), "перестановочный тест": perm, "поисковое": v["exploratory"]}
        # устойчивость: без трёх проб-случаев с наиболее нетипичным профилем
        if len(v["case"]) > 4:
            nm = LB.loc[v["ref"]]
            iqr = (nm.quantile(.75) - nm.quantile(.25)).replace(0, np.nan)
            atyp = (((LB.loc[v["case"]] - nm.median()) / iqr).abs() > 3).mean(axis=1).sort_values(ascending=False)
            drop3 = list(atyp.index[:3])
            rd, _ = S.ols(LB, meta, [s for s in v["case"] if s not in drop3], v["ref"], v["cov"])
            qd = S.bh(rd.p.to_numpy())
            row.update({"без 3 нетипичных проб-случаев": ", ".join(drop3), "q < 0,05 без них": int((qd < 0.05).sum()),
                        "мин. q без них": float(np.nanmin(qd)), "p < 0,05 без них": int((rd.p < 0.05).sum())})
        summ.append(row)
        volcano(r, figd / f"Вулкан_{v['name']}", v["label"])
        if not v["name"].endswith("_men") and len(sig):
            D, _ = S.design(meta, v["case"], v["ref"], v["cov"])
            X = np.column_stack([np.ones(len(D)), D.to_numpy()])
            im = np.where(D.group.to_numpy() == 1)[0]
            for f in sig:
                y = LB.loc[D.index, f].to_numpy()
                sgn = np.sign(r.loc[f, "log2FC"])
                rec = {"сравнение": v["name"], "compound": f, "name": names.get(f, f), "log2FC": r.loc[f, "log2FC"], "q": r.loc[f, "q"]}
                for kk in (1, 2, 3):
                    o = im[np.argsort(-sgn * y[im])[:kk]]
                    keep = np.setdiff1d(np.arange(len(D)), o)
                    Xk, yk = X[keep], y[keep]
                    XtX = np.linalg.pinv(Xk.T @ Xk)
                    b = XtX @ Xk.T @ yk
                    res = yk - Xk @ b
                    se = np.sqrt((res ** 2).sum() / (len(keep) - Xk.shape[1]) * XtX[1, 1])
                    from scipy import stats as _st
                    rec[f"p без {kk} крайн."] = 2 * _st.t.sf(abs(b[1] / se), len(keep) - Xk.shape[1])
                rec["крайние пробы"] = ", ".join(D.index[im[np.argsort(-sgn * y[im])[:3]]])
                rec["обнаружено: случай"] = f"{int(det.loc[v['case'], f].sum())}/{len(v['case'])}"
                rec["обнаружено: сравнение"] = f"{int(det.loc[v['ref'], f].sum())}/{len(v['ref'])}"
                robust.append(rec)
        sheets[f"{v['name']} топ"[:31]] = r.head(50)
    sheets["Сводка"] = pd.DataFrame(summ)
    if robust:
        sheets["Устойчивость q<0,05"] = pd.DataFrame(robust)

    # 5. избранные соединения и оценка по списку
    focus = []
    for fc in cfg.get("focus_compounds", []):
        f = info.index[((info.mz - fc["mz"]).abs() < 0.003) & ((info.rt_min - fc["rt"]).abs() < 0.05)]
        if len(f):
            focus.append((fc["name"], ft.loc[f[0], "representative"]))
        else:
            print(f"Избранное соединение не найдено: {fc}")
    targets = [(n, L[[rep]].rename(columns={rep: n})) for n, rep in focus]
    if cfg.get("score_compounds"):
        lst = pd.read_csv(cfg["score_compounds"]).compound
        comps = [x for x in lst if x in L.columns]
        Z = (L[comps] - L[comps].mean()) / L[comps].std()
        targets.append(("оценка по списку", Z.mean(axis=1).rename("оценка по списку").to_frame()))
        print(f"Оценка по списку: {len(comps)} из {len(lst)} соединений найдены")
    mrows, arows, trows = [], [], []
    for tname, Lt in targets:
        for k, v in enumerate(V):
            if min(len(v["case"]), len(v["ref"])) < 3:
                continue
            r, used = S.ols(Lt, meta, v["case"], v["ref"], v["cov"])
            x = r.iloc[0]
            auc, lo, hi = S.auc_ci(Lt.loc[v["case"]].iloc[:, 0].to_numpy(), Lt.loc[v["ref"]].iloc[:, 0].to_numpy(), rng, S.P["auc_bootstrap"])
            pp = S.perm_ols(Lt, meta, v["case"], v["ref"], v["cov"], S.P["model_permutations"], np.random.RandomState(S.P["seed"] + 5)).iloc[0] \
                if (len(v["case"]) < small or len(v["ref"]) < small) else np.nan
            mrows.append({"соединение / оценка": tname, "сравнение": v["name"], "ковариаты": "+".join(used), "n случай": int(x.n_case),
                          "n сравнение": int(x.n_ref), "разность (log2FC или z)": x.log2FC, "ДИ low": x.CI_low, "ДИ high": x.CI_high,
                          "p": x.p, "p перестановочный": pp, "AUC": auc, "AUC ДИ low": lo, "AUC ДИ high": hi})
            if v["name"].endswith("_men"):
                continue
            for role, mname, cv, ex in age_models(meta, v["case"] + v["ref"], v["cov"]):
                ra, ua = S.ols(Lt, meta, v["case"], v["ref"], cv, ex)
                y = ra.iloc[0]
                arows.append({"соединение / оценка": tname, "сравнение": v["name"], "роль": role, "модель возраста": mname,
                              "ковариаты": "+".join(ua), "разность": y.log2FC, "ДИ low": y.CI_low, "ДИ high": y.CI_high, "p": y.p})
        for tr in cfg.get("trends", []):
            for men in (False, True):
                gs = [sets_for(meta, clin, cfg, tr["column"], lv, men) for lv in tr["levels"]]
                if min(len(g) for g in gs) < 2:
                    continue
                res = S.jonckheere([Lt.loc[g].iloc[:, 0].to_numpy() for g in gs], rng, S.P["jt_permutations"], S.P["auc_bootstrap"])
                trows.append({"соединение / оценка": tname, "тренд": tr["name"], "пробы": "только мужчины" if men else "все",
                              "n": "/".join(str(len(g)) for g in gs), **res})
    if mrows:
        sheets["Избранные и оценка"] = pd.DataFrame(mrows)
        sheets["Возраст, чувствительность"] = pd.DataFrame(arows)
    if trows:
        sheets["Тренды"] = pd.DataFrame(trows)

    # 6. классификация
    crow = []
    for cname in cfg.get("classification", []):
        v = next(x for x in V if x["name"] == cname)
        idx = v["case"] + v["ref"]
        y = np.r_[np.ones(len(v["case"])), np.zeros(len(v["ref"]))].astype(int)
        rho = LB.corrwith(meta["contam_index"], method="spearman") if "contam_index" in meta else pd.Series(0.0, index=LB.columns)
        ex_cat = features.panel_excluded(ft.compound_category.reindex(LB.columns).fillna(""))
        pool = [c for c in LB.columns if not ex_cat[c] and abs(rho[c]) < S.P["pool_max_abs_rho_index"]]
        Z = np.column_stack([meta.loc[idx, "sex"].map({"M": 1.0, "F": 0.0}).to_numpy(float), meta.loc[idx, "age"].to_numpy(float)])
        plt.rcParams.update(F.RC)
        fig, ax = plt.subplots(figsize=(8.5 / 2.54, 8 / 2.54))
        fpr = np.linspace(0, 1, 101)
        curves = {}
        for kk, (m, Xm, lab_, col) in enumerate([("panel", LB.loc[idx, pool].to_numpy(), "панель (top-k)", "#08519c"),
                                                  ("plsda", LB.loc[idx, pool].to_numpy(), "PLS-DA", "#d94801"),
                                                  ("covariate", Z, "пол + возраст", "#636363")]):
            aucs, tprs, chosen, ks = S.nested_cv(Xm, y, m, S.P["seed"] + 10 * kk)
            pp, _ = S.perm_test(Xm, y, m, aucs.mean(), S.P["seed"] + 10 * kk + 1, S.P["n_perm"]) if S.P["n_perm"] else (np.nan, None)
            crow.append({"сравнение": cname, "модель": lab_, "n случай": len(v["case"]), "n сравнение": len(v["ref"]),
                         "признаков": Xm.shape[1], "AUC": aucs.mean(), "AUC 2,5 %": np.percentile(aucs, 2.5),
                         "AUC 97,5 %": np.percentile(aucs, 97.5), "p перестановочный": pp, "перестановок": S.P["n_perm"]})
            curves[lab_] = tprs.mean(0)
            ax.plot(fpr, tprs.mean(0), color=col, lw=1.2, label=f"{lab_}: AUC {F.comma(aucs.mean())}, p = {F.fmt_q(pp)}")
        ax.plot([0, 1], [0, 1], ls=":", c="k", lw=0.7)
        ax.set(xlabel="1 − специфичность", ylabel="Чувствительность")
        ax.set_title(f"{v['label']}: вложенная кросс-валидация {S.P['cv_folds']} × {S.P['cv_repeats']}", loc="left", fontsize=7)
        ax.legend(fontsize=6, frameon=False, loc="lower right")
        F.comma_axis(ax, x=True)
        F.save(fig, figd / f"ROC_{cname}")
        pd.DataFrame({"1_минус_специфичность": fpr, **curves}).to_csv(figd / f"ROC_{cname}.csv", index=False,
                                                                     encoding="utf-8-sig", sep=";", decimal=",")
    if crow:
        sheets["Классификация"] = pd.DataFrame(crow)

    with pd.ExcelWriter(out / "Подгруппы.xlsx") as w:
        for k, v in sheets.items():
            v.to_excel(w, sheet_name=k[:31], index=False)
            v.to_csv(out / f"{re.sub(r'[^0-9A-Za-zА-Яа-яЁё_]+', '_', k)}.csv", index=False, encoding="utf-8-sig")
    pd.set_option("display.width", 200)
    print(sheets["Сводка"].to_string(index=False))
    print(f"\nГотово: {out}")


if __name__ == "__main__":
    main()
