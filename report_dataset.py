#!/usr/bin/env python3
"""Отчёт по любой выборке после run_all.py: текст с числами (Markdown и Word), сводные таблицы, рисунки находок,
рисунки маркеров из списка (если он задан) и рисунок путей — на русском языке, с десятичной запятой.
Те же пункты, что в отчёте этапа 1 (s107), но без привязки к конкретной выборке.

    METAB_SETTINGS=datasets/ИМЯ.json python report_dataset.py [--top 12]
Результат: <OUT>/report/ — Отчёт_<ИМЯ>.md (.docx при наличии pandoc), Таблицы_<ИМЯ>.xlsx, рисунки/ (TIFF 600 dpi, PDF,
CSV с данными на каждый рисунок, сводные PNG).
"""
import argparse
import shutil
import subprocess
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pipeline import config as C
from pipeline import figs_ru as F

GL = getattr(C, "GROUP_LABELS", {}) or {}
CAT_RU = {"endogenous": "эндогенное", "annotated (high score)": "аннотация MS-DIAL (высокая)", "putative (low score)":
          "аннотация MS-DIAL (низкая)", "unknown": "неизвестное", "ambiguous": "неоднозначное",
          "possible drug (low score)": "возможно лекарство", "possible food (low score)": "возможно пища",
          "possible tobacco (low score)": "возможно табак", "drug": "лекарство", "food": "пища", "tobacco": "табак",
          "contaminant": "контаминант"}


def lab(g):
    return GL.get(g, g)


def c(x, d=2):
    return F.comma(x, d) if pd.notna(x) else "н/д"


def qtxt(q):
    if pd.isna(q):
        return "н/д"
    if q >= 0.001:
        return c(q, 3)
    m, e = f"{q:.1e}".split("e")
    sup = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
    return f"{m.replace('.', ',')} × 10{str(int(e)).translate(sup)}"


def ptxt(p):
    return "≤ 0,001" if pd.notna(p) and p <= 0.001 + 1e-12 else qtxt(p)


def load():
    T = Path(C.OUT) / "tables"
    Lf = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    L = Lf.drop(columns=["rt_min", "mz", "annotation", "annotation_conf"]).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    meta["study"] = meta.study.astype(bool)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    study = meta.index[meta.study]
    ana = list(study) + [i for i in meta.index[meta.kind == "QC"] if i in L.index]
    imp_any = ft.loc[L.columns, [c_ for c_ in ft.columns if c_.startswith("imputed_")]].fillna(0).sum(axis=1) > 0
    det = ~((L.loc[ana] == L.loc[ana].min()) & imp_any)
    return T, L.loc[study], meta.loc[study], det.loc[study], ft


def tab_csv(T, n):
    p = T / f"{n}.csv"
    return pd.read_csv(p) if p.exists() else None


def finding_figures(name, spec, st, L, meta, det, ft, top, out, label_prefix="Находка"):
    """Рисунки находок сравнения: отдельные TIFF/PDF/CSV и сводный PNG."""
    case = list(meta.index[meta.group == spec["case"]])
    ref = list(meta.index[meta.group == spec["ref"]])
    if spec.get("sex"):
        case = [s for s in case if meta.loc[s, "sex"] == spec["sex"]]
        ref = [s for s in ref if meta.loc[s, "sex"] == spec["sex"]]
    f = st[st.finding.astype(bool)].sort_values("p_model").head(top)
    if not len(f):
        return []
    groups = [(lab(spec["case"]), case, F.PALETTE[1]), (lab(spec["ref"]), ref, F.PALETTE[2])]
    plt.rcParams.update(F.RC)
    d = out / name
    d.mkdir(parents=True, exist_ok=True)
    items = []
    for k, (rep, r) in enumerate(f.iterrows(), 1):
        nm = str(r.get("name", rep))
        ttl = (f"{k}. {nm}\n$m/z$ {c(ft.loc[rep, 'mz'], 4)} · {c(ft.loc[rep, 'rt_min'], 2)} мин\n"
               f"q = {F.fmt_q(r.q_model)} · log$_2$FC = {c(r.beta_model)} · AUC = {c(r.AUC)}")
        items.append((rep, ttl))
        fig, ax = plt.subplots(figsize=(7 / 2.54, 7.8 / 2.54))
        F.boxpanel(ax, L[rep], det[rep], groups, ttl, seed=k)
        F.save(fig, d / f"{label_prefix}_{k:02d}")
        pd.DataFrame({"проба": case + ref, "группа": [lab(spec["case"])] * len(case) + [lab(spec["ref"])] * len(ref),
                      "пол": meta.loc[case + ref, "sex"].to_numpy(), "возраст": meta.loc[case + ref, "age"].to_numpy(),
                      "log2_интенсивность_PQN": L.loc[case + ref, rep].round(4).to_numpy(),
                      "обнаружено_MS-DIAL": det.loc[case + ref, rep].to_numpy()}).to_csv(
            d / f"{label_prefix}_{k:02d}.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")
    n = len(items)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(17 / 2.54, 7.5 / 2.54 * nrow), squeeze=False,
                            gridspec_kw={"hspace": 1.05, "wspace": 0.45})
    for k, (ax, (rep, ttl)) in enumerate(zip(axs.flat, items)):
        F.boxpanel(ax, L[rep], det[rep], groups, ttl, seed=k + 1, wrap=30, fontsize=6.5)
        if k % ncol:
            ax.set_ylabel("")
    for ax in list(axs.flat)[n:]:
        ax.axis("off")
    fig.savefig(d / f"{label_prefix}_сводный.png", dpi=300, bbox_inches="tight")
    fig.savefig(d / f"{label_prefix}_сводный.pdf", bbox_inches="tight")
    plt.close(fig)
    return items


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--top", type=int, default=12, help="сколько находок показать на рисунках каждого сравнения")
    a = ap.parse_args()
    name = Path(C.OUT).name.replace("results_", "") or "выборка"
    T, L, meta, det, ft = load()
    out = Path(C.OUT) / "report"
    figd = out / "рисунки"
    figd.mkdir(parents=True, exist_ok=True)
    demo, dtest = tab_csv(T, "demographics"), tab_csv(T, "demographics_tests")
    summ, mv, ns = tab_csv(T, "summary_univariate"), tab_csv(T, "multivariate_CV"), tab_csv(T, "normalization_sensitivity")
    grp, pw, pws = tab_csv(T, "sensitivity_grouping"), tab_csv(T, "pathways_appendix"), tab_csv(T, "pathways_seed_summary")
    rep_sum, rep_tab = tab_csv(T, "replication_summary"), tab_csv(T, "replication_markers")
    logt = (Path(C.OUT) / "log.txt").read_text(encoding="utf-8") if (Path(C.OUT) / "log.txt").exists() else ""

    n_feat = len(ft)
    n_det = int(ft.pass_detection.astype(bool).sum())
    n_kept = int(ft.kept.astype(bool).sum())
    n_comp = int(ft.is_representative.fillna(False).astype(bool).sum())
    md = [f"# Отчёт по выборке {name}", "",
          f"Создан автоматически ({date.today():%d.%m.%Y}) программой report_dataset.py по результатам {C.OUT}/. "
          "Все числа взяты из таблиц результатов.", "", "## 1. Выборка", ""]
    if demo is not None:
        md += ["| группа | n | пол М/Ж | возраст, среднее ± SD | медиана (диапазон) |", "|---|---|---|---|---|"]
        for _, r in demo.iterrows():
            md.append(f"| {lab(r.group)} | {r.n} | {r.male}/{r.female} | {c(r.age_mean, 1)} ± {c(r.age_sd, 1)} | "
                      f"{c(r.age_median, 0)} ({c(r.age_min, 0)}–{c(r.age_max, 0)}) |")
        if dtest is not None and len(dtest.dropna()):
            md += ["", "Различия групп: " + "; ".join(f"{t.test}: p = {qtxt(t.p)}" for t in dtest.dropna().itertuples()) + "."]
    md += ["", "## 2. Обработка", "",
           f"Таблица MS-DIAL: {n_feat} признаков. Фильтр обнаружения (QC ≥ 80 %, хотя бы одна группа ≥ 50 %): {n_det}; "
           f"фильтр воспроизводимости (RSD в QC ≤ 30 %): {n_kept}. Объединение ионов одного соединения "
           f"(ΔRT ≤ {c(C.GROUP_RT_TOL)} мин, ρ ≥ {c(C.GROUP_MIN_CORR, 1)}): {n_comp} соединений. Нормализация PQN, "
           "импутация ½ минимума признака, log₂. Модель: log₂ ~ группа + пол + возраст"
           + (" + индекс экзогенных соединений" if getattr(C, "USE_CONTAM_INDEX", True) else "") +
           ", поправка Бенджамини–Хохберга. Находка — соединение, которое удовлетворяет всем критериям: q < 0,05; "
           "различие в парах, подобранных по возрасту внутри пола; различие с контролями низкого индекса; нет различия "
           "между контролями высокого и низкого индекса; не экзогенное.", ""]
    for line in logt.splitlines():
        if line.startswith(("Коррекция межсерийного", "Дрейф", "Индекс загрязнения", "Индекс экзогенного")):
            md.append(f"- {line}")
    md += ["", "## 3. Результаты сравнений", ""]
    xl = {}
    if summ is not None:
        xl["Сводка сравнений"] = summ
    for name_c, spec in C.COMPARISONS.items():
        p = T / f"stats_{name_c}.csv"
        if not p.exists():
            continue
        st = pd.read_csv(p, index_col=0)
        sig = st.q_model < C.FDR
        fnd = st.finding.astype(bool)
        via = int(st.get("finding_via_ctrl_not_detected", pd.Series(False, index=st.index)).fillna(False).astype(bool).sum())
        md += [f"### {lab(spec['case'])} — {lab(spec['ref'])}", "",
               f"Соединений с q < 0,05: {int(sig.sum())} (выше — {int((sig & (st.beta_model > 0)).sum())}, ниже — "
               f"{int((sig & (st.beta_model < 0)).sum())}). Находок: {int(fnd.sum())} (выше — "
               f"{int((fnd & (st.beta_model > 0)).sum())}, ниже — {int((fnd & (st.beta_model < 0)).sum())}); из них "
               f"не обнаружены ни в одном контроле: {via}. Минимальное q: {qtxt(st.q_model.min())}.", ""]
        top = st[fnd].sort_values("p_model").head(a.top)
        if len(top):
            md += ["| № | соединение | m/z | RT, мин | log₂FC | q | AUC | категория |", "|---|---|---|---|---|---|---|---|"]
            for k, (rep, r) in enumerate(top.iterrows(), 1):
                md.append(f"| {k} | {r.get('name', rep)} | {c(ft.loc[rep, 'mz'], 4)} | {c(ft.loc[rep, 'rt_min'], 2)} | "
                          f"{c(r.beta_model)} | {qtxt(r.q_model)} | {c(r.AUC)} | {CAT_RU.get(r.compound_category, r.compound_category)} |")
            md += ["", f"Рисунки: `report/рисунки/{name_c}/` (по одному на соединение: TIFF, PDF, CSV; сводный PNG).", ""]
        finding_figures(name_c, spec, st, L, meta, det, ft, a.top, figd)
        xl[f"Находки {name_c}"[:31]] = st[fnd].sort_values("p_model")
        xl[f"Все {name_c}"[:31]] = st.sort_values("p_model")
    if mv is not None:
        md += ["## 4. Классификация (повторная кросс-валидация, отбор признаков внутри обучающих блоков)", "",
               "| сравнение | набор | модель | n | AUC (5–95 %) | перестановочный p |", "|---|---|---|---|---|---|"]
        for r in mv.dropna(subset=["AUC_mean"]).itertuples():
            md.append(f"| {r.comparison} | {r.set} | {r.model} | {int(r.n_case)}/{int(r.n_ref)} | {c(r.AUC_mean)} "
                      f"({c(r.AUC_p5)}–{c(r.AUC_p95)}) | {ptxt(r.perm_p)} |")
        md.append("")
        xl["Классификация"] = mv
    md += ["## 5. Анализы чувствительности", ""]
    if ns is not None:
        for _, r in ns.iterrows():
            md.append(f"- {r.comparison}: нормализация MSTUS вместо PQN — q < 0,05 {r.get('q<FDR_MSTUS', 'н/д')} "
                      f"(PQN {r.get('q<FDR_PQN', 'н/д')}); находок "
                      f"PQN {r.findings_PQN}, MSTUS {r.findings_MSTUS}, общих {r.findings_overlap}; без проб с низким "
                      f"фактором разведения — находок {r.findings_without_lowdilution} (общих с основным {r.findings_overlap_main}).")
        xl["Чувствительность норм."] = ns
    if grp is not None:
        for cmp_, g in grp.groupby("comparison"):
            md.append(f"- {cmp_}: пороги объединения ионов ΔRT {c(g.rt_tol_min.min())}–{c(g.rt_tol_min.max())} мин, "
                      f"ρ {c(g.min_rho.min(), 1)}–{c(g.min_rho.max(), 1)}: сохраняется {c(g.retained_pct.min(), 1)}–"
                      f"{c(g.retained_pct.max(), 1)} % находок основного расчёта.")
        xl["Пороги объединения"] = grp
    md.append("")
    if pw is not None and len(pw):
        md += ["## 6. Пути (mummichog, приложение)", ""]
        for cmp_, g in pw.groupby("comparison"):
            s = g[g.q_BH < 0.05]
            txt = ", ".join(f"{F.RU.get(p, p)} (q = {c(q, 3)})" for p, q in zip(s.pathway, s.q_BH)) if len(s) else "ни один путь не достиг q < 0,05"
            md.append(f"- {cmp_}: {txt}.")
            miss = F.pathways_figure(g, figd / f"Пути_{cmp_}", title=f"{cmp_}")
            if miss:
                md.append(f"  (без перевода на рисунке: {len(miss)} назв.)")
        if pws is not None:
            for r in pws.itertuples():
                md.append(f"- Устойчивость к начальному значению генератора ({r.n_seeds} значений), {r.comparison}, "
                          f"{F.RU.get(r.pathway, r.pathway)}: q {c(r.q_min, 3)}–{c(r.q_max, 3)}, q < 0,05 в {c(100 * r.share_q05, 0)} % повторов.")
        md += ["", "Результат mummichog зависит от случайных перестановок; пути приводятся как дополнительная информация.", ""]
        xl["Пути"] = pw
    if rep_sum is not None and rep_tab is not None:
        md += ["## 7. Проверка заданного списка маркеров", "",
               f"Маркеров в списке: {int(rep_sum.markers.sum())}; найдены в данных: {int(rep_sum.quantified.sum())}; "
               f"то же направление: {int(rep_sum.same_direction_any_candidate.sum())}; q < 0,05: "
               f"{int(rep_sum.replicated_q05_any_candidate.sum())}.", ""]
        rt = rep_tab.sort_values("q_model").drop_duplicates(["marker", "comparison"])
        ok = rt[rt.finding_this_study.fillna(False).astype(bool)]
        md.append("Удовлетворили всем критериям находки: " + (", ".join(ok.marker) if len(ok) else "ни один") + ".")
        for cmp_, g in ok.groupby("comparison"):
            st = pd.read_csv(T / f"stats_{cmp_}.csv", index_col=0)
            reps = [ft.loc[f, "representative"] for f in g.feature]
            st2 = st.loc[[r for r in dict.fromkeys(reps) if r in st.index]].copy()
            st2["name"] = [g.marker[g.feature.map(ft.representative) == r].iloc[0] for r in st2.index]
            finding_figures(f"{cmp_}_маркеры", C.COMPARISONS[cmp_], st2, L, meta, det, ft, 99, figd, "Маркер")
        md += ["", "Рисунки маркеров: `report/рисунки/<сравнение>_маркеры/`.", ""]
        xl["Маркеры списка"] = rt
    md += ["## Примечания", "",
           "- Аннотации MS-DIAL с низкой оценкой и без MS/MS — предположительные (уровень MSI 3–4); название не означает "
           "идентификацию.",
           "- Рисунки: ящик — медиана и квартили, усы — 5–95-й процентили; открытые символы — значения, не обнаруженные "
           "MS-DIAL и заполненные ½ минимума признака; log₂-интенсивности после коррекции серий по QC и PQN.",
           "- Все расчёты воспроизводимы: начальное значение генератора случайных чисел — " + str(C.SEED) + "."]
    mdp = out / f"Отчёт_{name}.md"
    mdp.write_text("\n".join(md), encoding="utf-8")
    with pd.ExcelWriter(out / f"Таблицы_{name}.xlsx") as w:
        for k, v in xl.items():
            v.to_excel(w, sheet_name=k[:31], index=not isinstance(v.index, pd.RangeIndex))
    if shutil.which("pandoc"):
        subprocess.run(["pandoc", mdp.name, "-o", mdp.with_suffix(".docx").name], cwd=out, check=True)
    print(f"Отчёт: {mdp}" + (" (+ .docx)" if shutil.which("pandoc") else " (pandoc не найден — .docx не собран)"))


if __name__ == "__main__":
    main()
