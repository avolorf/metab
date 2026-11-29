#!/usr/bin/env python3
"""Повтор статистической части run_all.py (шаги 4–9) для s107 по сохранённой обработанной матрице и исправленным
метаданным — когда изменились только метаданные проб (возраст, пол), а предобработка от них не зависит.

Предобработка (фильтры, коррекция серий, PQN, импутация, log2), объединение ионов, индекс экзогенного сигнала и
категории берутся из results_s107/tables (processed_log2_matrix.csv, features.csv, samples.csv, contaminant_series.csv):
от возраста и пола проб они не зависят. Метаданные (возраст, пол) — из metadata/metadata_s107.csv.
Пересчитываются: описание выборки, одномерная статистика и находки, пары по возрасту, многомерные модели, кандидаты
(столбцы статистики), сверка с маркерами ABC, пути (mummichog), рисунки 04–07, экспорт для внешних сервисов.
Части, требующие исходной таблицы MS-DIAL и не зависящие от возраста, сохраняются из прежнего запуска: рисунок QC
(01), сравнение PQN / MSTUS в normalization_sensitivity (столбцы MSTUS), масса и MSI кандидатов.

    METAB_DATASET=s107 python rerun_stats_s107.py                   # результат — results_s107/ (перезапись)
    METAB_DATASET=s107 python rerun_stats_s107.py --validate --out /tmp/x   # прежние метаданные: проверка воспроизведения
"""
import argparse
import os
import random
import shutil
from pathlib import Path

os.environ.setdefault("METAB_DATASET", "s107")
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from pipeline import config as C, features, stats as st, multivariate, plots, pathways, replication
from run_all import export_external

SRC = Path("results_s107")
T = SRC / "tables"


def info_all_from_ids(ft):
    """Сведения обо всех признаках (в т. ч. удалённых фильтрами) из идентификатора «RT_m/z_аннотация»."""
    rows = {}
    for f in ft.index:
        rt, mz, ann = f.split("_", 2)
        conf = "unknown" if ann.strip() == "Unknown" else ("low" if ann.startswith("low score:") else "high")
        rows[f] = dict(rt_min=float(rt), mz=float(mz), annotation=ann.replace("low score: ", "") if ann != "Unknown" else "",
                       annotation_conf=conf)
    d = pd.DataFrame.from_dict(rows, orient="index")
    k = ft.index[ft.kept.astype(bool)]
    d.loc[k, ["rt_min", "mz", "annotation_conf"]] = ft.loc[k, ["rt_min", "mz", "annotation_conf"]].to_numpy()
    d.loc[k, "annotation"] = ft.loc[k, "annotation"].fillna("").astype(str).to_numpy()
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(SRC))
    ap.add_argument("--validate", action="store_true", help="метаданные из samples.csv прежнего запуска (проверка)")
    a = ap.parse_args()
    np.random.seed(C.SEED)
    random.seed(C.SEED)
    out = Path(a.out)
    fig = out / "figures"
    for sub in ["tables", "figures", "external", "pathways"]:
        (out / sub).mkdir(parents=True, exist_ok=True)
    old_log = (SRC / "log.txt").read_text(encoding="utf-8").splitlines()
    log_lines = []

    def log(s=""):
        print(s)
        log_lines.append(str(s))

    # ---------------- сохранённая обработка
    Lfull = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    info = Lfull[["rt_min", "mz", "annotation", "annotation_conf"]].copy()
    info["annotation"] = info.annotation.fillna("").astype(str)
    L = Lfull.drop(columns=["rt_min", "mz", "annotation", "annotation_conf"]).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    meta["study"] = meta.study.astype(bool)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    for c in ["kept", "pass_detection", "presence_absence", "is_representative"]:
        ft[c] = ft[c].fillna(False).astype(bool)
    series = pd.read_csv(T / "contaminant_series.csv", index_col=0)
    if not a.validate:
        md = pd.read_csv(C.METADATA, dtype={"sample": str}).set_index("sample")
        md["age"] = pd.to_numeric(md.age, errors="coerce")
        s = meta.index[meta.kind == "sample"]
        ch = [(i, meta.loc[i, c], md.loc[i, c], c) for i in s for c in ["age", "sex"]
              if i in md.index and not (pd.isna(meta.loc[i, c]) and pd.isna(md.loc[i, c])) and meta.loc[i, c] != md.loc[i, c]]
        for i, o, n, c in ch:
            meta.loc[i, c] = n
        log("Повтор статистики по сохранённой матрице (rerun_stats_s107.py); изменения метаданных: " +
            ("; ".join(f"№ {i}: {c} {o} → {n}" for i, o, n, c in ch) or "нет"))
        if "code" in md:
            meta["code"] = md.code.reindex(meta.index).where(meta.kind == "sample", meta.get("code"))
    study = meta.index[meta.study]
    demo, demo_tests = st.demographics(meta)
    log("\nВозраст и пол по группам:\n" + demo.round(1).to_string(index=False))
    log(demo_tests.assign(p=demo_tests.p.map(lambda x: f"{x:.3g}")).to_string(index=False))

    kept = ft.index[ft.kept]
    assert list(kept) == list(L.columns)
    groups = ft.loc[kept, ["representative", "compound", "n_ions", "ion_relations", "is_representative"]].copy()
    reps = groups.index[groups.is_representative]
    cats = ft.loc[kept, ["category", "compound_category"]]
    names = ft.loc[kept, "display_name"]
    comp_cat = cats.loc[reps, "compound_category"]

    # ---------------- 4. одномерная статистика
    Lc = L.loc[study, reps]
    res, infos, pairs_all = {}, [], []
    for name, spec in C.COMPARISONS.items():
        r, inf, pairs = st.run_comparison(Lc, meta, name, spec, comp_cat)
        r.insert(0, "name", names[r.index])
        r.insert(1, "n_ions", groups.loc[r.index, "n_ions"])
        res[name] = r
        infos.append(inf)
        pairs_all.append(pairs)
    summ = pd.DataFrame(infos)
    log("\nОдномерная статистика (уровень соединений):\n" + summ.to_string(index=False))

    # чувствительность: PQN-часть и без проб с низким фактором разведения (столбцы MSTUS — из прежнего запуска)
    ns = pd.read_csv(T / "normalization_sensitivity.csv")
    low = meta.loc[study][meta.loc[study, "dilution_PQN"] < C.LOW_DILUTION_FACTOR]
    meta_s = meta.copy()
    meta_s.loc[low.index, "study"] = False
    for i, row in ns.iterrows():
        name = row.comparison
        r0 = res[name]
        ns.loc[i, "q<FDR_PQN"] = int((r0.q_model < C.FDR).sum())
        ns.loc[i, "findings_PQN"] = int(r0.finding.sum())
        r, _, _ = st.run_comparison(L.loc[meta_s.index[meta_s.study], reps], meta_s, name, C.COMPARISONS[name], comp_cat)
        s0, s3 = set(r0.index[r0.q_model < C.FDR]), set(r.index[r.q_model < C.FDR])
        ns.loc[i, ["q_without_lowdilution", "overlap_with_main", "findings_without_lowdilution", "findings_overlap_main"]] = [
            len(s3), len(s0 & s3), int(r.finding.sum()), len(set(r0.index[r0.finding]) & set(r.index[r.finding]))]

    # ---------------- 5. многомерный анализ
    rho_ci = Lc.corrwith(meta.loc[study, "contam_index"], method="spearman")
    ex_cat = features.panel_excluded(comp_cat)
    ex_rho = rho_ci.abs() >= C.PANEL_MAX_ABS_RHO_CONTAM
    pool = list(Lc.columns[~ex_cat & ~ex_rho])
    log(f"\nПул для моделей: {len(pool)} соединений")
    mv_rows, curves, zpairs_all = [], {}, []
    for k, (name, spec) in enumerate(C.COMPARISONS.items()):
        case, ref = st.comparison_sets(meta, spec)
        pr = pairs_all[k]
        zp = st.contam_match(meta, case, ref).assign(comparison=name)
        zpairs_all.append(zp)
        sets_ = {"all": (case, ref), "matched": (list(pr.case), list(pr.ref)), "contam_matched": (list(zp.case), list(zp.ref))}
        for label, (cs, rf) in sets_.items():
            need = C.MIN_PAIRS_CV if label != "all" else C.CV_FOLDS
            if min(len(cs), len(rf)) < need:
                mv_rows.append(dict(comparison=name, set=label, n_case=len(cs), n_ref=len(rf),
                                    model=f"не оценивается: {min(len(cs), len(rf))} < {need} на группу"))
                continue
            rows, cv = multivariate.evaluate(Lc, meta, cs, rf, pool, label, C.SEED + k, names)
            for r_ in rows:
                r_["comparison"] = name
            mv_rows += rows
            curves.setdefault(name, {}).update(cv)
    sel_tabs = [r_["selection"].assign(comparison=r_["comparison"]) for r_ in mv_rows if isinstance(r_.get("selection"), pd.DataFrame)]
    mv_rows = [{k_: v_ for k_, v_ in r_.items() if k_ != "selection"} for r_ in mv_rows]
    mv = pd.DataFrame(mv_rows)
    cols = ["comparison", "set", "model", "n_case", "n_ref", "n_features", "AUC_mean", "AUC_sd", "AUC_p5", "AUC_p95",
            "Q2", "perm_p", "n_perm", "most_selected"]
    mv = mv[[c for c in cols if c in mv]]
    log("\nМногомерные модели:\n" + mv.drop(columns=["most_selected"], errors="ignore").round(3).to_string(index=False))

    # ---------------- 6. кандидаты (статистика), находки
    cur = pd.read_csv(T / "candidates_curated.csv", index_col=0)
    for c in ["hmdb", "kegg", "name_en", "name", "category", "focus"]:
        if c in cur:
            cur[c] = cur[c].fillna("").astype(str)
    for name in C.COMPARISONS:
        r = res[name]
        for i, row in cur.iterrows():
            f = row.feature
            if isinstance(f, str) and f in groups.index and groups.loc[f, "compound"] in set(groups.loc[r.index, "compound"]):
                rep = groups.index[(groups.compound == groups.loc[f, "compound"]) & groups.is_representative][0]
                for c in ["beta_model", "q_model", "p_matched", "p_lowindex", "p_ctrl_hi_vs_lo", "finding"]:
                    if f"{name}:{c}" in cur:
                        cur.loc[i, f"{name}:{c}"] = r.loc[rep, c]
    ftab = pd.read_csv(T / "features.csv", index_col=0)          # как в прежнем запуске (без приведения типов)
    ftab["kept"] = ftab.kept.astype(bool)
    ftab["rho_contam_index"] = rho_ci.reindex(ftab.index)
    sheets = {}
    find = []
    for name, r in res.items():
        f = r[r.finding].copy()
        f.insert(0, "comparison", name)
        find.append(f)
        sheets[f"stats_{name}"] = r.join(groups[["compound", "ion_relations"]]).join(
            ftab[["rt_min", "mz", "annotation", "annotation_conf"] + [f"det_{g}" for g in C.STUDY_GROUPS] +
                 [f"imputed_{g}" for g in C.STUDY_GROUPS]]).sort_values("p_model")
    findings = pd.concat(find)
    log("Находки: " + ", ".join(f"{n} {int(r.finding.sum())}" for n, r in res.items()))

    # ---------------- 6б. сверка с маркерами ABC
    info_all = info_all_from_ids(ft)
    rep_tab, rep_sum = replication.run(C.PRIOR_MARKERS, info_all, ftab, res, log)

    # ---------------- 7. пути
    excl = list(ftab.index[ftab.kept & ftab.compound_category.isin(features.EXPOSURE)])
    pws, sets = [], []
    for k, name in enumerate([n for n in ["BC_vs_Control", "BC_vs_PC", "PC_vs_Control"] if n in C.COMPARISONS]):
        rf, _, _ = st.run_comparison(L.loc[study], meta, name, C.COMPARISONS[name], cats.compound_category)
        pw, s_ = pathways.run(rf, info, name, out / "pathways" / name, excl, C.SEED + k)
        pws.append(pw)
        sets.append(s_)
        plots.pathways(pw, fig / f"A1_pathways_{name}", f"mummichog: {name}")
    log("\nПути (mummichog):\n" + pd.DataFrame(sets).to_string(index=False))

    # ---------------- 8. рисунки, зависящие от статистики
    for k, (name, spec) in enumerate(C.COMPARISONS.items()):
        r = res[name]
        plots.volcano(r, name, names, fig / f"04_volcano_{name}")
        plots.heatmap(Lc, meta, r, names, comp_cat, spec["case"], spec["ref"], fig / f"05_heatmap_{name}", name)
        fnd = list(r[r.finding].sort_values("p_model").index[:16])
        plots.boxplots(L.loc[study], meta, fnd, names, fig / f"06_findings_{name}", f"{name}: находки")
        singles = []
        case, ref = st.comparison_sets(meta, spec)
        y = np.r_[np.ones(len(case)), np.zeros(len(ref))].astype(int)
        endo = r[r.finding & r.compound_category.isin(["endogenous", "annotated (high score)"])].sort_values("p_model")
        for f in endo.index[:6]:
            s = Lc.loc[case + ref, f].to_numpy()
            auc, lo_, hi_ = multivariate.boot_auc(y, s, C.SEED)
            fpr, tpr, _ = roc_curve(y, s if np.median(s[y == 1]) >= np.median(s[y == 0]) else -s)
            singles.append((names[f], fpr, tpr, auc, lo_, hi_))
        if name in curves:
            plots.roc(curves[name], singles, name, fig / f"07_roc_{name}")

    # ---------------- 9. экспорт
    export_external(L, Lc, meta, res, ftab, cur, out / "external", cats)
    prev = {k: pd.read_csv(T / f"{k}.csv", index_col=None) for k in ["presence_absence", "low_dilution_samples", "candidates_mass_mismatch"]}
    sheets.update({"demographics": demo, "demographics_tests": demo_tests, "summary_univariate": summ, "findings": findings,
                   "multivariate_CV": mv, "replication_summary": rep_sum, "replication_markers": rep_tab,
                   "normalization_sensitivity": ns, "panel_selection": pd.concat(sel_tabs, ignore_index=True),
                   "candidates_curated": cur, "age_matched_pairs": pd.concat(pairs_all),
                   "contam_matched_pairs": pd.concat(zpairs_all), "samples": meta, "contaminant_series": series,
                   "features": ftab, "pathways_appendix": pd.concat(pws), "pathways_settings": pd.DataFrame(sets)})
    sheets["log"] = pd.DataFrame({"log": old_log + ["", "=" * 60] + log_lines})
    order = ["log", "demographics", "demographics_tests", "summary_univariate", "findings", "multivariate_CV",
             "replication_summary", "replication_markers", "rt_shift_anchors", "normalization_sensitivity", "panel_selection",
             "candidates_curated", "candidates_mass_mismatch", "low_dilution_samples", "presence_absence", "age_matched_pairs",
             "contam_matched_pairs", "samples", "contaminant_series"] + [f"stats_{n}" for n in C.COMPARISONS] + \
            ["features", "pathways_appendix", "pathways_settings"]
    with pd.ExcelWriter(out / "results.xlsx") as w:
        for k in order:
            if k in sheets:
                d = sheets[k]
                d.to_excel(w, sheet_name=k[:31], index=not isinstance(d.index, pd.RangeIndex))
                d.to_csv(out / "tables" / f"{k}.csv", index=not isinstance(d.index, pd.RangeIndex))
            elif k in prev:
                prev[k].to_excel(w, sheet_name=k[:31], index=False)
                if out != SRC:
                    prev[k].to_csv(out / "tables" / f"{k}.csv", index=False)
    if out != SRC:
        shutil.copy(T / "processed_log2_matrix.csv", out / "tables" / "processed_log2_matrix.csv")
    (out / "log.txt").write_text("\n".join(old_log + ["", "=" * 60] + log_lines), encoding="utf-8")
    print(f"\nГотово → {out}")


if __name__ == "__main__":
    main()
