"""Таблицы «было / стало»: прежний расчёт по клиническим подгруппам (results_s107_clinical) против v3
(results_s107_clinical_v3). Блоки разделены: стероиды — только в steroids/Block_A_before_after.xlsx, блок Б (без
стероидов) — в clinical/Block_B_before_after.xlsx. Переклассифицированные пробы — sample_changes_v3.csv (обе папки).

    python compare_v3.py --clinical s107_clinical_groups_v3.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "results_s107_clinical"
NEW = HERE.parent / "results_s107_clinical_v3"
KEY = ["n_case", "n_ref", "log2FC", "CI95_low", "CI95_high", "p", "q", "AUC", "AUC_CI95_low", "AUC_CI95_high"]


def rd(p):
    return pd.read_csv(p, encoding="utf-8-sig") if Path(p).exists() else pd.DataFrame()


def side(old, new, on, cols):
    o = old.rename(columns={c: f"{c} (было)" for c in cols if c in old})
    n = new.rename(columns={c: f"{c} (стало)" for c in cols if c in new})
    keep_o = on + [f"{c} (было)" for c in cols if c in old]
    keep_n = on + [f"{c} (стало)" for c in cols if c in new]
    m = o[keep_o].merge(n[keep_n], on=on, how="outer") if len(old) else n[keep_n]
    order = on + [x for c in cols for x in (f"{c} (было)", f"{c} (стало)") if x in m]
    m = m[order]
    m.insert(len(on), "есть в прежнем расчёте", m[f"{cols[2]} (было)"].notna() if f"{cols[2]} (было)" in m else False)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clinical", required=True)
    a = ap.parse_args()
    if not (OLD / "steroids").exists():
        print(f"Нет прежнего расчёта {OLD} (прежние группы) — таблицы «было / стало» не строятся")
        return
    clin = pd.read_csv(a.clinical)
    ch = clin[clin.changed.astype(str).str.lower().isin(["true", "1"])][
        ["sample_no", "code", "stage_group", "grade_group", "stage_v3", "grade_v3", "pT_text", "note"]]
    ch = ch.rename(columns={"stage_group": "стадия (было)", "grade_group": "степень (было)", "stage_v3": "стадия (стало)",
                            "grade_v3": "степень (стало)"})
    ns = lambda d: (d.groupby("sample_no").size())
    for d in ("steroids", "clinical"):
        ch.to_csv(NEW / d / "sample_changes_v3.csv", index=False, encoding="utf-8-sig")

    # ---------------- блок А
    oA, nA = rd(OLD / "steroids/steroids_S1_S2_models.csv"), rd(NEW / "steroids/steroids_S1_S2_models.csv")
    for d in (oA, nA):
        d.rename(columns={"q_BH_3_glucuronides": "q"}, inplace=True)
    A1 = side(oA, nA, ["compound", "analysis", "comparison"], KEY + ["p_permutation"])
    oS, nS = rd(OLD / "steroids/steroids_S2_stage_adj_sensitivity.csv"), rd(NEW / "steroids/steroids_S2_stage_adj_sensitivity.csv")
    for d in (oS, nS):
        d["model"] = d.model.str.replace(r"узлы [\d/]+ лет", "узлы …", regex=True)
        d.rename(columns={"AUC_crude": "AUC", "AUC_crude_CI95_low": "AUC_CI95_low", "AUC_crude_CI95_high": "AUC_CI95_high"}, inplace=True)
    A2 = side(oS, nS, ["compound", "model"], ["n_case", "n_ref", "log2FC", "CI95_low", "CI95_high", "p", "AUC",
                                              "AUC_adjusted", "AUC_adj_CI95_low", "AUC_adj_CI95_high"])
    oT, nT = rd(OLD / "steroids/steroids_trend_jonckheere.csv"), rd(NEW / "steroids/steroids_trend_jonckheere.csv")
    A3 = side(oT, nT, ["compound", "subset", "order"], ["n", "concordance", "concordance_CI95_low", "concordance_CI95_high",
                                                        "p_asymptotic", "p_permutation"])
    A4 = rd(NEW / "steroids/main_BC_vs_Control_without_63_glucuronides.csv")
    A5 = rd(NEW / "steroids/steroids_age_sensitivity_S1_S2_S3.csv")
    with pd.ExcelWriter(NEW / "steroids/Block_A_before_after.xlsx") as w:
        A1.to_excel(w, sheet_name="Модели S1-S3", index=False)
        A2.to_excel(w, sheet_name="S2+стадия, возраст", index=False)
        A5.to_excel(w, sheet_name="Возраст S1-S3 (новое)", index=False)
        A3.to_excel(w, sheet_name="Тренды", index=False)
        A4.to_excel(w, sheet_name="РМП-контроль без 63", index=False)
        ch.to_excel(w, sheet_name="Переклассиф. пробы", index=False)

    # ---------------- блок Б
    oU, nU = rd(OLD / "clinical/untargeted_summary.csv"), rd(NEW / "clinical/untargeted_summary.csv")
    B1 = side(oU, nU, ["analysis"], ["n_case", "n_ref", "compounds", "q<0.05", "p<0.05", "min_q"])
    oP, nP = rd(OLD / "clinical/peptide_score_S1_S2_models.csv"), rd(NEW / "clinical/peptide_score_S1_S2_models.csv")
    for d in (oP, nP):
        d.rename(columns={"difference_z": "log2FC"}, inplace=True)
    B2 = side(oP, nP, ["analysis", "comparison"], ["n_case", "n_ref", "log2FC", "CI95_low", "CI95_high", "p", "p_permutation",
                                                   "AUC", "AUC_CI95_low", "AUC_CI95_high"]).rename(
        columns=lambda c: c.replace("log2FC", "разность z"))
    oJ, nJ = rd(OLD / "clinical/peptide_score_trend_jonckheere.csv"), rd(NEW / "clinical/peptide_score_trend_jonckheere.csv")
    B3 = side(oJ, nJ, ["subset", "order"], ["n", "concordance", "concordance_CI95_low", "concordance_CI95_high", "p_permutation"])
    oC, nC = rd(OLD / "clinical/classification_S1_nested_cv.csv"), rd(NEW / "clinical/classification_S1_nested_cv.csv")
    B4 = side(oC, nC, ["model"], ["n_T1", "n_Ta", "n_features", "AUC_mean", "AUC_sd", "AUC_p2.5", "AUC_p97.5", "perm_p"]) \
        if len(nC) else pd.DataFrame({"примечание": ["классификация v3 ещё не рассчитана"]})
    tops = {}
    for S in ("S1", "S2"):
        o, n = rd(OLD / f"clinical/untargeted_{S}_all_compounds.csv"), rd(NEW / f"clinical/untargeted_{S}_all_compounds.csv")
        ids = list(dict.fromkeys(list(n.sort_values("p").compound.head(20)) + list(o.sort_values("p").compound.head(20))))
        cols = ["log2FC", "CI_low", "CI_high", "p", "q", "AUC"]
        t = n.set_index("compound").reindex(ids)[["name"] + cols].join(
            o.set_index("compound").reindex(ids)[cols], lsuffix=" (стало)", rsuffix=" (было)")
        t["в топ-20 по p"] = ["стало и было" if (i in set(n.sort_values("p").compound.head(20)) and i in set(o.sort_values("p").compound.head(20)))
                               else "стало" if i in set(n.sort_values("p").compound.head(20)) else "было" for i in ids]
        tops[S] = t.reset_index()
    nS3 = rd(NEW / "clinical/untargeted_S3_top.csv")
    M1 = rd(NEW / "main_comparison/summary_before_after.csv")
    M2 = rd(NEW / "main_comparison/table5_compounds_before_after.csv")
    with pd.ExcelWriter(NEW / "clinical/Block_B_before_after.xlsx") as w:
        B1.to_excel(w, sheet_name="Ненаправленное, сводка", index=False)
        tops["S1"].to_excel(w, sheet_name="S1 топ-20 было-стало", index=False)
        tops["S2"].to_excel(w, sheet_name="S2 топ-20 было-стало", index=False)
        nS3.to_excel(w, sheet_name="S3 q<0.05 (новое)", index=False)
        B2.to_excel(w, sheet_name="Пептидная оценка", index=False)
        B3.to_excel(w, sheet_name="Пептидная оценка, тренд", index=False)
        B4.to_excel(w, sheet_name="Классификация S1", index=False)
        M1.to_excel(w, sheet_name="РМП-контроль без 63", index=False)
        M2.to_excel(w, sheet_name="14 соед. табл. 5", index=False)
        ch.to_excel(w, sheet_name="Переклассиф. пробы", index=False)
    print("Блок А:", NEW / "steroids/Block_A_before_after.xlsx")
    print("Блок Б:", NEW / "clinical/Block_B_before_after.xlsx")
    print(B1.to_string(index=False))
    print(B4.to_string(index=False))


if __name__ == "__main__":
    main()
