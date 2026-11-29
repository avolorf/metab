#!/usr/bin/env python3
"""Обновление статистики в T1_ABC_markers_in_s107_checked.xlsx по текущим results_s107/tables (после
rerun_stats_s107.py, например после исправления возраста). Рисунки ABC показывают только AUC (от возраста не зависит)
и не меняются. Признак № 8 (N-ацетилтриптофан) удалён фильтром RSD и пересчитывается только abc_table5_check.py по
исходной таблице MS-DIAL; здесь его значения не меняются (в Notes добавляется оговорка).

    python report_s107/abc_table5_update_stats.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results_s107" / "tables"
F = ROOT / "report_s107" / "abc_table5" / "T1_ABC_markers_in_s107_checked.xlsx"


def main():
    st = pd.read_csv(T / "stats_BC_vs_Control.csv", index_col=0)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    det = pd.read_excel(F, sheet_name="Details_s107", index_col=0)
    wb = load_workbook(F)

    def cols(ws):
        return {c.value: c.column for c in ws[1]}

    w1, wd, wi = wb["T1_ABC_markers_in_s107"], wb["Details_s107"], wb["Isomers"]
    c1, cd, ci = cols(w1), cols(wd), cols(wi)
    changes = []
    for k, (no, r) in enumerate(det.iterrows(), start=2):
        if not bool(r.kept):
            continue
        rep = ft.loc[r.feature, "representative"]
        s = st.loc[rep]
        new = {"log2FC_adjusted (beta_model)": s.beta_model, "q_adjusted (BH)": s.q_model, "p_model": s.p_model,
               "log2FC_matched (median paired diff.)": s.log2FC_matched, "p_matched (Wilcoxon signed-rank, paired)": s.p_matched,
               "n_pairs_nonzero": s.n_pairs_nonzero, "AUC": s.AUC, "log2FC_lowindex": s.log2FC_lowindex, "p_lowindex": s.p_lowindex,
               "log2FC_ctrl_hi_vs_lo": s.log2FC_ctrl_hi_vs_lo, "p_ctrl_hi_vs_lo": s.p_ctrl_hi_vs_lo, "finding": bool(s.finding)}
        for c, v in new.items():
            old = wd.cell(k, cd[c]).value
            wd.cell(k, cd[c]).value = None if (isinstance(v, float) and np.isnan(v)) else (v.item() if hasattr(v, "item") else v)
            if c in ("q_adjusted (BH)", "finding") and str(old) != str(v):
                changes.append((no, c, old, v))
        # T1: строка с тем же № (порядок строк совпадает с Details)
        t1 = {"log2FC (adjusted)": s.beta_model, "q (adjusted)": s.q_model, "p (matched pairs)": s.p_matched, "AUC": s.AUC}
        for c, v in t1.items():
            w1.cell(k, c1[c]).value = float(v)
        fin_old = w1.cell(k, c1["Finding (all criteria)"]).value
        w1.cell(k, c1["Finding (all criteria)"]).value = "yes" if s.finding else "no"
        if (fin_old == "yes") != bool(s.finding):
            changes.append((no, "T1 finding", fin_old, s.finding))
    for k in range(2, wi.max_row + 1):
        f = wi.cell(k, ci["feature"]).value
        if f in ft.index and bool(ft.loc[f, "kept"]):
            s = st.loc[ft.loc[f, "representative"]]
            for c in ["beta_model", "q_model", "p_matched", "AUC"]:
                wi.cell(k, ci[c]).value = float(s[c])
            wi.cell(k, ci["finding"]).value = bool(s.finding)
    wn = wb["Notes"]
    note = ("Статистика (кроме № 8) обновлена по results_s107 после исправления возраста № 63 (61 → 48 лет); "
            "№ 8 удалён фильтром RSD и рассчитан abc_table5_check.py по исходной таблице MS-DIAL при прежнем возрасте № 63 "
            "(влияние на log2FC — в третьем знаке).")
    if not any(str(c.value).startswith("Статистика (кроме № 8)") for c in wn["A"]):
        wn.cell(wn.max_row + 1, 1).value = note
    wb.save(F)
    print("изменения q / находок:", changes or "нет")


if __name__ == "__main__":
    main()
