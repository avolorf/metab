"""Основное сравнение «РМП — контроль» (как в опубликованных работах) без № 63: 63 РМП против 40 контролей.

Та же матрица, модель (log2 ~ группа + пол + возраст + индекс), подбор пар по возрасту внутри пола, сравнения с
контролями низкого индекса и правило находок, что в основном анализе s107 (run_all.py); № 63 исключается из
сравнения. Матрица (фильтры, коррекция серий, PQN, импутация, объединение ионов, индекс) — та же, что в основном
анализе: исходной таблицы MS-DIAL для полной переобработки без № 63 нет (см. README_v3.md).
Выход: <out>/main_BC_vs_Control_without_63.xlsx — сводка «было / стало», 14 соединений табл. 5 [П1], изменившиеся
находки (без стероидов); три глюкуронида — отдельно, в папке блока А (steroids/main_BC_vs_Control_without_63_glucuronides.csv).
"""
import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import prepare_matrix_results as prepare_matrix  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from pipeline import config as C, stats as st  # noqa: E402
import run_clinical_v3 as rc  # noqa: E402   (ols, auc_ci, STEROIDS, find_feature)

T5 = [(1, "Val-Leu", "4.145_231.17009"), (2, "Glu-Ile-Val", "2.569_360.21317"), (3, "Phe-Ile-Arg", "8.114_435.27164"),
      (4, "Leu-Leu-Arg", "7.898_401.28769"), (5, "Leu-Leu-Tyr", "9.225_408.24966"), (6, "Глутаминилпролин", "2.578_244.12926"),
      (7, "Leu-Thr-Ser", "2.683_320.18234"), (8, "N-ацетилтриптофан", "6.336_245.09233"), (9, "LysoPE(20:4/0:0)", "15.815_502.2934"),
      (10, "Изомер инозина", "2.016_269.08798"), (11, "5-Гидроксиомепразол", "8.794_362.12485"), (12, "2-Иминобиотин", "5.736_244.11153"),
      (13, "(3S)-3-[(2S)-2-амино-3-гидроксибутил]пирролидин-2-он", "7.413_173.12859"),
      (14, "2-амино-3-{[2-(пиридин-4-ил)этил]сульфанил}пропановая кислота", "12.449_249.06613")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(HERE.parent / "results_s107_clinical_v3" / "main_comparison"))
    ap.add_argument("--exclude", default="63")
    a = ap.parse_args()
    out = Path(a.out).resolve() if Path(a.out).is_absolute() else (Path.cwd() / a.out).resolve()
    M = prepare_matrix.build()
    out.mkdir(parents=True, exist_ok=True)
    meta, L, groups, info, comp_cat = M["meta"], M["L"], M["groups"], M["info"], M["comp_cat"]
    reps = M["reps"]
    spec = C.COMPARISONS["BC_vs_Control"]
    ex = [x.strip() for x in a.exclude.split(",")]
    res, summ, keyrows = {}, [], []
    rng = np.random.RandomState(C.SEED)
    for ver, drop in [("было (104: 64 РМП / 40 контроль)", []), (f"стало (без № {', '.join(ex)})", ex)]:
        m = meta.copy()
        m.loc[drop, "study"] = False
        study = m.index[m.study]
        r, inf, pairs = st.run_comparison(L.loc[study, reps], m, "BC_vs_Control", spec, comp_cat)
        case, ref = st.comparison_sets(m, spec)
        o, _ = rc.ols(L.loc[study, reps], m, case, ref, C.COVARIATES)
        r = r.join(o[["CI_low", "CI_high"]])
        res[ver] = r
        summ.append({"версия": ver, "РМП": len(case), "контроль": len(ref), "пар по возрасту": inf["matched_pairs"],
                     "соединений": len(r), "q < 0,05": int((r.q_model < C.FDR).sum()),
                     "q < 0,05: ↑ / ↓": f"{int(((r.q_model < C.FDR) & (r.beta_model > 0)).sum())} / {int(((r.q_model < C.FDR) & (r.beta_model < 0)).sum())}",
                     "находки": int(r.finding.sum()),
                     "находки ↑ / ↓": f"{int((r.finding & (r.beta_model > 0)).sum())} / {int((r.finding & (r.beta_model < 0)).sum())}",
                     "в т. ч. по правилу «не обнаружено в контролях»": int(r.get("finding_via_ctrl_not_detected", pd.Series(False)).sum())})
        items = [(f"№ {n}", nm, next((c for c in L.columns if c.startswith(pref)), None)) for n, nm, pref in T5] + \
                [("глюкуронид", nm, rc.find_feature(info, mz, rt)) for nm, mz, rt in rc.STEROIDS]
        for no, nm, f in items:
            row = {"версия": ver, "источник": "табл. 5 [П1]" if no.startswith("№") else "три глюкуронида", "№": no, "соединение": nm}
            if f is None:
                row["примечание"] = "признак удалён фильтром RSD QC (31 %) — в матрице нет; пересчёт требует исходной таблицы MS-DIAL"
                keyrows.append(row)
                continue
            rep = groups.loc[f, "representative"]
            x = r.loc[rep]
            auc, lo, hi = rc.auc_ci(L.loc[case, rep].to_numpy(), L.loc[ref, rep].to_numpy(), rng, 2000)
            row.update({"признак-представитель": rep, "log2FC": x.beta_model, "ДИ 95 % low": x.CI_low, "ДИ 95 % high": x.CI_high,
                        "p": x.p_model, "q": x.q_model, "AUC": auc, "AUC ДИ low": lo, "AUC ДИ high": hi,
                        "p в парах (Уилкоксон)": x.p_matched, "p против контролей с низким индексом": x.p_lowindex,
                        "p контроли high vs low": x.p_ctrl_hi_vs_lo, "категория": x.compound_category, "находка": bool(x.finding)})
            keyrows.append(row)
    S = pd.DataFrame(summ)
    K = pd.DataFrame(keyrows)
    b, s = list(res)
    f0, f1 = set(res[b].index[res[b].finding]), set(res[s].index[res[s].finding])
    ch = pd.DataFrame({"compound": sorted(f0 ^ f1)})
    ch["было находкой"] = ch.compound.isin(f0)
    ch["стало находкой"] = ch.compound.isin(f1)
    for v, tag in [(b, "было"), (s, "стало")]:
        for c in ["beta_model", "q_model", "p_matched", "p_lowindex", "p_ctrl_hi_vs_lo"]:
            ch[f"{c} ({tag})"] = res[v].reindex(ch.compound)[c].to_numpy()
    print(S.to_string(index=False))
    print(f"находки: общих {len(f0 & f1)}, выбыло {len(f0 - f1)}, добавилось {len(f1 - f0)}")
    # блоки разделены: глюкурониды стероидов — только в папку блока А (steroids/), остальное — без стероидов
    excl = pd.read_csv(out.parent / "excluded_steroid_features_for_block_B.csv")
    steroid_comp = set(excl.compound_representative)
    ch = ch[~ch.compound.isin(steroid_comp)]
    K5, KA = K[K["источник"] != "три глюкуронида"], K[K["источник"] == "три глюкуронида"]
    with pd.ExcelWriter(out / "main_BC_vs_Control_without_63.xlsx") as w:
        S.to_excel(w, sheet_name="Сводка было-стало", index=False)
        K5.to_excel(w, sheet_name="14 соединений табл. 5", index=False)
        ch.to_excel(w, sheet_name="Изменившиеся находки", index=False)
    S.to_csv(out / "summary_before_after.csv", index=False, encoding="utf-8-sig")
    K5.to_csv(out / "table5_compounds_before_after.csv", index=False, encoding="utf-8-sig")
    ch.to_csv(out / "changed_findings.csv", index=False, encoding="utf-8-sig")
    dA = out.parent / "steroids"
    dA.mkdir(exist_ok=True)
    KA.to_csv(dA / "main_BC_vs_Control_without_63_glucuronides.csv", index=False, encoding="utf-8-sig")
    print(f"изменившиеся находки без стероидов: {len(ch)}")
    print(K[["версия", "№", "соединение", "log2FC", "q", "AUC", "находка"]].to_string(index=False))


if __name__ == "__main__":
    main()
