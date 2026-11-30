"""S3 (МИРМП vs НМИРМП): проверка 28 соединений с q < 0,05 (блок Б) и анализ чувствительности «пептидной» оценки
по возрасту. Запускается после run_clinical_v3.py, результаты — <out>/clinical/S3_check/.

Для каждого из 28 соединений:
  * частота обнаружения (значение выше импутированного ½ минимума) в группах МИРМП, НМИРМП, PUNLMP и контроль;
    номера проб МИРМП с сигналом; сколько проб МИРМП выходят за 10-й / 90-й процентиль НМИРМП в сторону эффекта;
  * устойчивость к исключению одной пробы МИРМП (максимальный p при поочерёдном исключении каждой из 9);
  * корреляция со индексом экзогенных соединений (Спирмен; пробы S3 и все 104 пробы);
  * проверка аннотации MS-DIAL: лекарства, процедурные и лабораторные вещества, пищевые и средовые соединения
    (по теоретическим m/z ожидаемых ионов, ручной список ниже).
Повтор ненаправленного S3 без соединений, которые есть только у 1–3 пациентов (BH по оставшимся соединениям блока Б):
  F1 — соединение обнаружено (выше импутированного значения) не более чем у 3 из 61 пациента S3;
  F2 — F1 + без соединений, различие по которым задают 1–3 пациента МИРМП: после исключения 3 проб МИРМП, крайних в
       сторону эффекта (самых высоких при повышении, самых низких при понижении), p модели ≥ 0,05 или знак эффекта
       меняется;
  F3 — F2 + без соединений с аннотацией лекарства или процедурного / лабораторного вещества.
Внимание: BH пересчитывается по оставшимся соединениям; исключение соединений с наименьшими p уменьшает их ранги,
поэтому q остальных может вырасти.
«Пептидная» оценка: возраст линейно (основной), сплайном, категориями, без поправки — S1, S2, S3, S3_men, S3_PUNLMP.

    python s3_compound_check.py --clinical s107_clinical_groups_v3.csv
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CWD = Path.cwd()
sys.path.insert(0, str(HERE))
import prepare_matrix_results as prepare_matrix  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import run_clinical_v3 as rc  # noqa: E402

PROTON = 1.007276
# ручная проверка аннотаций: теоретическая моноизотопная масса M, ожидаемый ион, оценка
ANNOT = {
    "5.922_154.12273": ("лекарство (метаболит)", "C9H15NO", 153.11536, "[M+H]+",
                        "габапентин-лактам (2-азаспиро[4.5]декан-3-он, Gabapentin related compound A) — продукт "
                        "внутримолекулярной циклизации габапентина; m/z совпадает с [M+H]+. Признак приёма габапентина"),
    "7.097_168.10202": ("лекарство (примесь/метаболит)", "C9H13NO2", 167.09463, "[M+H]+",
                        "8-азаспиро[4.5]декан-7,9-дион (3,3-пентаметиленглутаримид) — родственное соединение габапентина; "
                        "в отличие от лактама снижено при МИРМП, связь с приёмом габапентина не подтверждается"),
    "8.499_281.16516": ("процедурное/лабораторное (аннотация не подтверждена)", "C11H26N2O6", 282.17909, "[M+H]+",
                        "бис-трис-пропан (буфер): [M+H]+ 283.1864 — m/z 281.1652 не совпадает (−2 Да); аннотация ложная"),
    "7.999_546.27991": ("лекарство (аннотация не подтверждена)", "C29H39NO9", 545.26248, "[M+H]+",
                        "гомохаррингтонин (омацетаксин): [M+H]+ 546.2698, отклонение +19 ppm; препарат для лечения "
                        "ХМЛ — у пациентов с РМП маловероятен; аннотация ложная. Тот же m/z 546.28 — у 8.22 мин (Unknown)"),
    "8.22_546.28467": ("неизвестно", None, None, None,
                       "m/z 546.2847 — как у признака 7.999 мин («гомохаррингтонин»); вероятно, изомеры одного вещества"),
    "6.885_313.14066": ("среда/пластик (аннотация сомнительна)", "C19H20O4", 312.13616, "[M+H]+",
                        "бензилбутилфталат (пластификатор): [M+H]+ 313.1434, отклонение −8.7 ppm"),
    "11.119_462.28519": ("лекарство (аннотация не подтверждена)", "C25H39NO4", 417.28791, "[M+H]+",
                         "латанопрост этиламид (биматопрост-подобный, глазные капли): [M+H]+ 418.2952 — m/z 462.2852 не "
                         "совпадает; аннотация ложная"),
    "7.009_435.12338": ("пищевое (аннотация не подтверждена)", "C21H22O10", 434.12130, "[M+H]+",
                        "нарингенин-7-O-глюкозид (цитрусовые): [M+H]+ 435.1286, отклонение −12 ppm"),
    "9.82_452.2547": ("неизвестно (аннотация не подтверждена)", "C24H39NO5S", 453.25489, "[M+H]+",
                      "метиловый эфир лейкотриена E4: [M+H]+ 454.2622 — не совпадает"),
    "11.613_203.17964": ("растительное (аннотация не подтверждена)", "C22H32O4", 360.23006, "[M+H]+",
                         "ферутинин: [M+H]+ 361.2373 — m/z 203.1796 возможен лишь как фрагмент; аннотация не подтверждена"),
    "7.779_321.14865": ("лекарство-подобное (аннотация не подтверждена)", "C19H22O3", 298.15689, "[M+Na]+",
                        "аннотация MS-DIAL — производное фибрата; m/z 321.1487 близко к [M+Na]+ 321.1461 (+8 ppm) — не подтверждено"),
}
DRUG_PROC = {k for k, v in ANNOT.items() if v[0].startswith(("лекарство", "процедурное"))}


def detection_mask(Lall, ft):
    """Обнаружение = значение выше импутированного (½ минимума -> одинаковое минимальное значение столбца)."""
    has_imp = (ft[["imputed_Control", "imputed_BC"]].fillna(0).sum(axis=1) > 0).reindex(Lall.columns).fillna(False)
    mn = Lall.min()
    det = ~(np.isclose(Lall, mn, atol=1e-9, rtol=0) & has_imp.to_numpy())
    return pd.DataFrame(det, index=Lall.index, columns=Lall.columns)


def drop_extreme(L, meta, mibc, nmibc, cov, extra, ks=(1, 2, 3)):
    """p и log2FC модели S3 после исключения k проб МИРМП, крайних в сторону эффекта (для всех столбцов L)."""
    D, _ = rc.design(meta, mibc, nmibc, cov, extra)
    X = np.column_stack([np.ones(len(D)), D.to_numpy()])
    Y = L.loc[D.index].to_numpy()
    im = np.where(D.group.to_numpy() == 1)[0]
    full, _ = rc.ols(L, meta, mibc, nmibc, cov, extra)
    sign = np.sign(full.log2FC.to_numpy())
    out = {}
    for k in ks:
        P_, B_ = np.empty(Y.shape[1]), np.empty(Y.shape[1])
        for j in range(Y.shape[1]):
            o = im[np.argsort(-sign[j] * Y[im, j])[:k]]
            keep = np.setdiff1d(np.arange(len(D)), o)
            Xk, yk = X[keep], Y[keep, j]
            XtX = np.linalg.pinv(Xk.T @ Xk)
            b = XtX @ Xk.T @ yk
            r = yk - Xk @ b
            dof = len(keep) - Xk.shape[1]
            se = np.sqrt((r ** 2).sum() / dof * XtX[1, 1])
            B_[j], P_[j] = b[1], 2 * stats.t.sf(abs(b[1] / se), dof)
        out[k] = pd.DataFrame({"log2FC": B_, "p": P_}, index=L.columns)
    return full, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--out", default=str(HERE.parent / "results_s107_clinical_v3"))
    ap.add_argument("--peptide_list", default=str(HERE / "peptide_score_list.csv"))
    a = ap.parse_args()
    clin_path = str((CWD / a.clinical).resolve())
    out = Path(a.out) if Path(a.out).is_absolute() else (CWD / a.out)
    dB = out / "clinical"
    dO = dB / "S3_check"
    dO.mkdir(parents=True, exist_ok=True)
    M = prepare_matrix.build(log=lambda *x: None)
    meta, L, info, groups, names = M["meta"], M["Lrep"], M["info"], M["groups"], M["names"]
    study = meta.index[meta.study]
    clin = pd.read_csv(clin_path) if clin_path.endswith(".csv") else pd.read_excel(clin_path)
    clin = clin.set_index(clin.sample_no.astype(str))
    meta["stage_group"] = clin.stage_v3.reindex(meta.index)
    meta["grade_group"] = clin.grade_v3.reindex(meta.index)
    bc, ctrl, pick = rc.subgroup_sets(meta, study)
    variants = rc.analyses(meta, pick)
    v = {x[0]: x for x in variants}
    _, S, mibc, nmibc, cov, extra, _ = v["S3"]
    punlmp = pick("stage_group", "PUNLMP")
    ft = pd.read_csv(prepare_matrix.T / "features.csv", index_col=0)

    # ---------------- обнаружение (проверка: доля импутированных совпадает с features.csv)
    Lall = M["L"].loc[study]
    qc = [i for i in meta.index[meta.kind == "QC"] if i in M["L"].index]
    det = detection_mask(M["L"].loc[list(study) + qc], ft).loc[study]     # импутация — по пробам и QC
    chk = pd.DataFrame({"imputed_BC_features.csv": ft.imputed_BC.reindex(Lall.columns),
                        "imputed_BC_mask": 1 - det.loc[bc].mean()})
    dev = (chk.iloc[:, 0] - chk.iloc[:, 1]).abs().max()
    print(f"проверка маски обнаружения: макс. отклонение доли импутированных у РМП = {dev:.2e}")
    if dev > 1e-6:
        raise SystemExit("маска обнаружения не совпадает с features.csv")

    allc = pd.read_csv(dB / "untargeted_S3_all_compounds.csv", index_col=0)
    top = allc[allc.q < 0.05].sort_values("p")
    ids = list(top.index)
    _, DX = drop_extreme(L[list(allc.index)], meta, mibc, nmibc, cov, extra)
    ci_all = meta.loc[study, "contam_index"]
    rows = []
    for c in ids:
        x, up = L[c], top.loc[c, "log2FC"] > 0
        dm = det.loc[mibc, c]
        q10, q90 = np.percentile(x[nmibc], [10, 90])
        beyond = int((x[mibc] > q90).sum()) if up else int((x[mibc] < q10).sum())
        hi = x[nmibc].max() if up else x[nmibc].min()
        outside = [s for s in mibc if (x[s] > hi if up else x[s] < hi)]
        order = sorted(mibc, key=lambda s: -x[s] if up else x[s])
        key = next((k for k in ANNOT if c.startswith(k + "_") or c.startswith(k)), None)
        an = ANNOT.get(key)
        rows.append({
            "compound": c, "name": names.get(c, c), "mz": info.loc[c, "mz"], "rt_min": info.loc[c, "rt_min"],
            "msdial_annotation": info.loc[c, "annotation"], "annotation_confidence": info.loc[c, "annotation_conf"],
            "compound_category": top.loc[c, "compound_category"], "direction_MIBC": "выше" if up else "ниже",
            "log2FC": top.loc[c, "log2FC"], "CI_low": top.loc[c, "CI_low"], "CI_high": top.loc[c, "CI_high"],
            "p": top.loc[c, "p"], "q": top.loc[c, "q"], "p_permutation": top.loc[c, "p_permutation"], "AUC": top.loc[c, "AUC"],
            "det_MIBC": f"{int(dm.sum())}/{len(mibc)}", "det_NMIBC": f"{int(det.loc[nmibc, c].sum())}/{len(nmibc)}",
            "det_PUNLMP": f"{int(det.loc[punlmp, c].sum())}/{len(punlmp)}", "det_Control": f"{int(det.loc[ctrl, c].sum())}/{len(ctrl)}",
            "det_MIBC_frac": dm.mean(), "det_NMIBC_frac": det.loc[nmibc, c].mean(),
            "n_patients_S3_detected": int(det.loc[mibc + nmibc, c].sum()),
            "MIBC_samples_with_signal": ", ".join(f"№ {s}" for s in mibc if dm[s]),
            "MIBC_beyond_NMIBC_P10_P90": f"{beyond}/{len(mibc)}",
            "MIBC_outside_NMIBC_range": f"{len(outside)}/{len(mibc)}",
            "MIBC_outside_NMIBC_range_samples": ", ".join(f"№ {s}" for s in outside),
            "MIBC_most_extreme_3": ", ".join(f"№ {s}" for s in order[:3]),
            **{f"p_without_{k}_extreme_MIBC": DX[k].loc[c, "p"] for k in DX},
            **{f"log2FC_without_{k}_extreme_MIBC": DX[k].loc[c, "log2FC"] for k in DX},
            "rho_index_S3": stats.spearmanr(x[mibc + nmibc], meta.loc[mibc + nmibc, "contam_index"])[0],
            "p_rho_index_S3": stats.spearmanr(x[mibc + nmibc], meta.loc[mibc + nmibc, "contam_index"])[1],
            "rho_index_104": stats.spearmanr(x[study], ci_all)[0],
            "p_rho_index_104": stats.spearmanr(x[study], ci_all)[1],
            "annotation_check": an[0] if an else ("неизвестно" if "Unknown" in c else "аннотация низкой достоверности; лекарством или процедурным веществом не является"),
            "annotation_comment": (an[4] + (f"; теор. {an[3]} {an[2] + PROTON if an[3] == '[M+H]+' else an[2] + 22.989218:.4f}, "
                                            f"Δ = {(info.loc[c, 'mz'] - (an[2] + PROTON if an[3] == '[M+H]+' else an[2] + 22.989218)) / info.loc[c, 'mz'] * 1e6:+.0f} ppm"
                                            if an[2] else "")) if an else "",
            "drug_or_procedural": key in DRUG_PROC,
        })
    T = pd.DataFrame(rows)
    # сигнал у пациентов группы, где соединение выше
    few = (allc.p < 0.05) & ((DX[3].p >= 0.05) | (np.sign(DX[3].log2FC) != np.sign(allc.log2FC)))   # различие задают ≤ 3 пробы МИРМП
    T["driven_by_1_3_MIBC"] = [bool(few[c]) for c in T.compound]
    T["n_signal_in_higher_group"] = [int(det.loc[mibc if r.direction_MIBC == "выше" else nmibc, r.compound].sum()) for r in T.itertuples()]
    T.to_csv(dO / "S3_28_compounds_check.csv", index=False, encoding="utf-8-sig")

    # совместная встречаемость сигнала у проб МИРМП (соединения, повышенные при МИРМП)
    upc = list(T.compound[T.direction_MIBC == "выше"])
    co = det.loc[mibc, upc].astype(int).T
    co.columns = [f"№ {s}" for s in mibc]
    co.insert(0, "name", [names.get(c, c) for c in upc])
    co.to_csv(dO / "S3_up_compounds_signal_by_MIBC_sample.csv", encoding="utf-8-sig", index_label="compound")
    # уровни (z относительно НМИРМП) для всех 28 соединений по пробам МИРМП
    z = ((L.loc[mibc, ids] - L.loc[nmibc, ids].mean()) / L.loc[nmibc, ids].std()).T
    z.columns = [f"№ {s}" for s in mibc]
    z.insert(0, "name", [names.get(c, c) for c in ids])
    z.to_csv(dO / "S3_28_compounds_z_vs_NMIBC_by_MIBC_sample.csv", encoding="utf-8-sig", index_label="compound")

    # клинические данные проб МИРМП
    mcols = [c for c in ["code", "stage_v3", "grade_v3", "pT_text", "tumour_diam_mm", "note"] if c in clin]
    mc = clin.loc[mibc, mcols].copy()
    mc.insert(0, "sex", meta.loc[mibc, "sex"]); mc.insert(1, "age", meta.loc[mibc, "age"])
    mc.insert(2, "contam_index", meta.loc[mibc, "contam_index"])
    mc["n_up_compounds_detected"] = det.loc[mibc, upc].sum(axis=1)
    mc["n_of_28_among_3_most_extreme"] = [sum(f"№ {s}" in str(x).split(", ") for x in T.MIBC_most_extreme_3) for s in mibc]
    mc["dilution_PQN"] = meta.loc[mibc, "dilution_PQN"]
    # насколько профиль пробы в целом нетипичен: доля соединений блока Б с |робастный z| > 3 относительно НМИРМП
    LB_ = L[list(allc.index)]
    iqr = (LB_.loc[nmibc].quantile(.75) - LB_.loc[nmibc].quantile(.25)).replace(0, np.nan)
    rz = ((LB_ - LB_.loc[nmibc].median()) / iqr).abs() > 3
    atyp = rz.mean(axis=1)
    mc["frac_block_B_compounds_robust_z_gt3"] = atyp.loc[mibc]
    mc["rank_atypical_among_61"] = atyp.loc[mibc + nmibc].rank(ascending=False).loc[mibc].astype(int)
    mc.to_csv(dO / "S3_MIBC_samples.csv", encoding="utf-8-sig", index_label="sample")

    # ---------------- повтор ненаправленного S3 с фильтрами
    keepB = list(allc.index)
    dS = det.loc[mibc + nmibc, keepB]
    n_tot = dS.sum()
    drug_all = pd.Series([any(c.startswith(k) for k in DRUG_PROC) for c in keepB], index=keepB)
    filters = {"F0: все соединения блока Б (основной расчёт)": pd.Series(True, index=keepB),
               "F1: без соединений, обнаруженных ≤ 3 пациентов S3": n_tot > 3,
               "F2: F1 + без соединений, различие по которым задают 1–3 пробы МИРМП": (n_tot > 3) & ~few,
               "F3: F2 + без лекарств и процедурных веществ (по аннотации)": (n_tot > 3) & ~few & ~drug_all}
    summ, lists = [], []
    for nm, keep in filters.items():
        k = keep[keep].index
        q = pd.Series(rc.bh(allc.loc[k, "p"].to_numpy()), index=k)
        sig = q.index[q < 0.05]
        summ.append({"фильтр": nm, "соединений": len(k), "исключено": len(keepB) - len(k), "q < 0,05": len(sig),
                     "q < 0,05 и p_perm < 0,001": int((allc.loc[sig, "p_permutation"] < 0.001).sum()),
                     "из 28 исходных: осталось с q < 0,05": len(set(sig) & set(ids)),
                     "новые (не в 28)": len(set(sig) - set(ids))})
        lists.append(pd.DataFrame({"фильтр": nm, "compound": sig, "name": [names.get(c, c) for c in sig],
                                   "log2FC": allc.loc[sig, "log2FC"].to_numpy(), "p": allc.loc[sig, "p"].to_numpy(),
                                   "q_filtered": q[sig].to_numpy(), "p_permutation": allc.loc[sig, "p_permutation"].to_numpy(),
                                   "in_original_28": [c in ids for c in sig]}))
    # S3 без трёх проб МИРМП с наиболее нетипичным профилем (они же — крайние в большинстве из 28 соединений)
    drop3 = list(atyp.loc[mibc].sort_values(ascending=False).index[:3])
    rD, _ = rc.ols(L[keepB], meta, [s for s in mibc if s not in drop3], nmibc, cov, extra)
    qD = pd.Series(rc.bh(rD.p.to_numpy()), index=keepB)
    sigD = qD.index[qD < 0.05]
    nmD = f"F4: все соединения, без проб МИРМП {', '.join('№ ' + s for s in drop3)} (6 vs 52)"
    summ.append({"фильтр": nmD, "соединений": len(keepB), "исключено": 0, "q < 0,05": len(sigD),
                 "q < 0,05 и p_perm < 0,001": np.nan, "из 28 исходных: осталось с q < 0,05": len(set(sigD) & set(ids)),
                 "новые (не в 28)": len(set(sigD) - set(ids))})
    lists.append(pd.DataFrame({"фильтр": nmD, "compound": sigD, "name": [names.get(c, c) for c in sigD],
                               "log2FC": rD.loc[sigD, "log2FC"].to_numpy(), "p": rD.loc[sigD, "p"].to_numpy(),
                               "q_filtered": qD[sigD].to_numpy(), "p_permutation": np.nan, "in_original_28": [c in ids for c in sigD]}))
    Sm = pd.DataFrame(summ)
    Lst = pd.concat(lists)
    Sm.to_csv(dO / "S3_filtered_reanalysis_summary.csv", index=False, encoding="utf-8-sig")
    Lst.to_csv(dO / "S3_filtered_reanalysis_compounds.csv", index=False, encoding="utf-8-sig")

    # ---------------- «пептидная» оценка: чувствительность по возрасту
    pl = pd.read_csv(a.peptide_list)
    comps = [c for c in pl.compound if c in L.columns]
    Z = (L[comps] - L[comps].mean()) / L[comps].std()
    Ls = Z.mean(axis=1).rename("peptide_score").to_frame()
    rng = np.random.RandomState(rc.P["seed"])
    ps = rc.age_sensitivity(meta, Ls, [dict(name="«пептидная» оценка", rep="peptide_score")], variants, rng,
                            names=("S1", "S2", "S3", "S3_men", "S3_PUNLMP"))
    ps = ps.rename(columns={"log2FC": "difference_z"})
    # S3 без трёх нетипичных проб МИРМП (как F4)
    r, used = rc.ols(Ls, meta, [s for s in mibc if s not in drop3], nmibc, cov, extra)
    x = r.iloc[0]
    ps = pd.concat([ps, pd.DataFrame([{"compound": "«пептидная» оценка", "analysis": "S3", "comparison": S["label"],
                                       "role": "чувствительность", "model": f"возраст линейно, без проб МИРМП {', '.join('№ ' + s for s in drop3)}",
                                       "covariates": "+".join(used), "n_case": int(x.n_case), "n_ref": int(x.n_ref),
                                       "difference_z": x.log2FC, "CI95_low": x.CI_low, "CI95_high": x.CI_high, "p": x.p}])])
    ps.to_csv(dB / "peptide_score_age_sensitivity.csv", index=False, encoding="utf-8-sig")

    with pd.ExcelWriter(dO / "S3_check.xlsx") as w:
        T.to_excel(w, sheet_name="28 соединений", index=False)
        co.to_excel(w, sheet_name="Сигнал по пробам МИРМП")
        z.to_excel(w, sheet_name="z vs НМИРМП по пробам")
        mc.to_excel(w, sheet_name="Пробы МИРМП")
        Sm.to_excel(w, sheet_name="Повтор с фильтрами", index=False)
        Lst.to_excel(w, sheet_name="Повтор, соединения", index=False)
        ps.to_excel(w, sheet_name="Пептиды, возраст", index=False)
    # ---------------- блок Б (для МНОИ): S3 — поисковое описание с таблицей устойчивости
    dl = ", ".join("№ " + s for s in drop3)
    R = pd.DataFrame({
        "соединение": T.compound, "m/z": T.mz.round(4), "RT, мин": T.rt_min.round(2),
        "аннотация MS-DIAL (достоверность)": T.msdial_annotation.fillna("") + " (" + T.annotation_confidence.astype(str) + ")",
        "проверка аннотации": T.annotation_check, "при МИРМП": T.direction_MIBC,
        "обнаружено: МИРМП": T.det_MIBC, "НМИРМП": T.det_NMIBC, "контроль": T.det_Control,
        "log2FC (9 vs 52)": T.log2FC.round(2), "95 % ДИ": [f"{a:.2f}; {b:.2f}" for a, b in zip(T.CI_low, T.CI_high)],
        "q (9 vs 52)": T.q, "p перестановочный": T.p_permutation, "AUC": T.AUC.round(2),
        f"log2FC без проб {dl} (6 vs 52)": rD.loc[T.compound, "log2FC"].round(2).to_numpy(),
        f"p без проб {dl}": rD.loc[T.compound, "p"].to_numpy(),
        f"q без проб {dl}": qD.loc[T.compound].to_numpy(),
        "p без 1 крайней пробы МИРМП": T.p_without_1_extreme_MIBC, "p без 2 крайних": T.p_without_2_extreme_MIBC,
        "p без 3 крайних": T.p_without_3_extreme_MIBC, "3 крайние пробы МИРМП": T.MIBC_most_extreme_3,
        "ρ с индексом (104 пробы)": T.rho_index_104.round(2)})
    note = pd.DataFrame({"примечание": [
        "S3 (МИРМП, 9, против НМИРМП, 52) — поисковое описание, не самостоятельный вывод.",
        f"Модель: log2 ~ подгруппа + пол + возраст + индекс; BH по {len(keepB)} соединениям блока Б; перестановочный тест — 10 000 перестановок меток.",
        f"28 соединений с q < 0,05. Без трёх проб МИРМП с наиболее нетипичным профилем ({dl}; они же крайние в большинстве "
        f"из 28 соединений) соединений с q < 0,05 нет: {len(sigD)} из {len(keepB)}.",
        f"Без проб {dl}: минимальное q = {qD.min():.3f}; соединений с p < 0,05 — {int((rD.p < 0.05).sum())} из {len(keepB)} "
        f"(в основном сравнении 9 против 52 — {int((allc.p < 0.05).sum())}).",
        "После исключения 1, 2 и 3 крайних проб МИРМП p < 0,05 сохраняют "
        + ", ".join(str(int((T[f'p_without_{k}_extreme_MIBC'] < 0.05).sum())) for k in (1, 2, 3)) + " из 28 соединений.",
        "Аннотации MS-DIAL низкой достоверности; лекарства и процедурные вещества проверены по теоретическим m/z "
        "(габапентин-лактам — признак приёма габапентина; «бис-трис-пропан», «гомохаррингтонин», «латанопрост этиламид» — m/z не совпадает).",
        "«Пептидная» оценка в S3 без тех же трёх проб: см. лист «Пептидная оценка, возраст»."]})
    R.to_csv(dB / "untargeted_S3_robustness.csv", index=False, encoding="utf-8-sig")
    note.to_csv(dB / "untargeted_S3_robustness_note.csv", index=False, encoding="utf-8-sig")
    rc.block_b_workbook(dB)
    with pd.ExcelWriter(dB / "Block_B_tables.xlsx", mode="a", engine="openpyxl", if_sheet_exists="replace") as w:
        note.to_excel(w, sheet_name="S3 поисковое, примечание", index=False)
        R.to_excel(w, sheet_name="S3 устойчивость", index=False)
        ps.to_excel(w, sheet_name="Пептидная оценка, возраст", index=False)

    pd.set_option("display.width", 250)
    print(T[["name", "direction_MIBC", "log2FC", "q", "det_MIBC", "det_NMIBC", "det_Control", "MIBC_outside_NMIBC_range",
             "p_without_1_extreme_MIBC", "p_without_3_extreme_MIBC", "rho_index_104", "annotation_check"]].round(3).to_string(index=False))
    print(Sm.to_string(index=False))
    print(ps[["analysis", "model", "n_case", "n_ref", "difference_z", "CI95_low", "CI95_high", "p"]].round(4).to_string(index=False))
    print(mc.to_string())


if __name__ == "__main__":
    main()
