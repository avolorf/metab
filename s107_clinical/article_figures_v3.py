"""Рисунки 1–3 для клинической статьи (блок Б, без стероидов) по группировке v3; подписи по-русски, десятичная запятая.

  Рис. 1 — «пептидная» оценка (54 пептида) по стадии (контроль, Ta, T1, МИРМП) и по степени (контроль, LG, HG);
  Рис. 2 — «вулканы» ненаправленного сравнения: S1 (T1 — Ta), S2 (HG — LG), S3 (МИРМП — НМИРМП, поисковое);
  Рис. 3 — ROC классификации S1 (T1 — Ta): вложенная CV 5 × 20, 1000 перестановок (кэш run_clinical_v3.py).
Выход: <out>/clinical/article_figures/Рис_N.{tif (600 dpi, LZW), pdf, csv}.

    python article_figures_v3.py --clinical s107_clinical_groups_v3.csv
"""
import argparse
import pickle
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
CWD = Path.cwd()
sys.path.insert(0, str(HERE))
import prepare_matrix_results as prepare_matrix  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import run_clinical_v3 as rc  # noqa: E402

plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5, "axes.linewidth": 0.6, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic"})
C = {"Контроль": "#7f7f7f", "Ta": "#9ecae1", "T1": "#3182bd", "МИРМП": "#08306b", "LG": "#fdae6b", "HG": "#d94801"}


def c(x, d=2):
    return f"{x:.{d}f}".replace(".", ",").replace("-", "−")


def fp(p):
    if p >= 0.001:
        return c(p, 3)
    m, e = f"{p:.1e}".split("e")
    return f"{m.replace('.', ',')} × 10$^{{{int(e)}}}$"


def comma_axis(ax, x=True, y=True):
    f = FuncFormatter(lambda v, _: (f"{v:g}").replace(".", ",").replace("-", "−"))
    if x:
        ax.xaxis.set_major_formatter(f)
    if y:
        ax.yaxis.set_major_formatter(f)


def save(fig, path):
    fig.savefig(f"{path}.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(f"{path}.pdf", bbox_inches="tight")
    plt.close(fig)


def boxes(ax, groups, score, seed):
    rng = np.random.RandomState(seed)
    for i, (lab, ids) in enumerate(groups):
        v = score[ids].to_numpy()
        ax.boxplot(v, positions=[i], widths=0.55, showfliers=False, patch_artist=True, whis=(5, 95),
                   boxprops=dict(facecolor=C[lab], alpha=0.35, edgecolor=C[lab]), medianprops=dict(color="k", lw=1.2),
                   whiskerprops=dict(color=C[lab]), capprops=dict(color=C[lab]))
        ax.scatter(i + rng.normal(0, 0.07, len(v)), v, s=8, color=C[lab], lw=0.3, edgecolors="white", zorder=3)
    ax.set_xticks(range(len(groups)), [f"{lab}\n(n = {len(ids)})" for lab, ids in groups])
    ax.set_ylabel("«Пептидная» оценка (средняя z-оценка)")
    comma_axis(ax, x=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--clinical", required=True)
    ap.add_argument("--out", default=str(HERE.parent / "results_s107_clinical_v3"))
    ap.add_argument("--peptide_list", default=str(HERE / "peptide_score_list.csv"))
    a = ap.parse_args()
    clin_path = str((CWD / a.clinical).resolve())
    out = Path(a.out) if Path(a.out).is_absolute() else (CWD / a.out)
    dB = out / "clinical"
    dF = dB / "article_figures"
    dF.mkdir(parents=True, exist_ok=True)
    M = prepare_matrix.build(log=lambda *x: None)
    meta, L = M["meta"], M["Lrep"]
    study = meta.index[meta.study]
    clin = pd.read_csv(clin_path) if clin_path.endswith(".csv") else pd.read_excel(clin_path)
    clin = clin.set_index(clin.sample_no.astype(str))
    meta["stage_group"] = clin.stage_v3.reindex(meta.index)
    meta["grade_group"] = clin.grade_v3.reindex(meta.index)
    bc, ctrl, pick = rc.subgroup_sets(meta, study)

    # ---------------- Рис. 1
    pl = pd.read_csv(a.peptide_list)
    comps = [x for x in pl.compound if x in L.columns]
    Z = (L[comps] - L[comps].mean()) / L[comps].std()
    score = Z.mean(axis=1)
    mod = pd.read_csv(dB / "peptide_score_S1_S2_models.csv").set_index("analysis")
    jt = pd.read_csv(dB / "peptide_score_trend_jonckheere.csv")
    jt = jt[jt.subset == "все"].set_index("order")
    gs = [("Контроль", ctrl), ("Ta", pick("stage_group", "Ta")), ("T1", pick("stage_group", "T1")),
          ("МИРМП", pick("stage_group", "T2plus"))]
    gg = [("Контроль", ctrl), ("LG", pick("grade_group", "LG")), ("HG", pick("grade_group", "HG"))]
    fig, axs = plt.subplots(1, 2, figsize=(17 / 2.54, 7.5 / 2.54), gridspec_kw={"width_ratios": [4, 3], "wspace": 0.3})
    boxes(axs[0], gs, score, 1)
    boxes(axs[1], gg, score, 2)
    axs[1].set_ylabel("")
    s1, s2, s3 = mod.loc["S1"], mod.loc["S2"], mod.loc["S3"]
    j1, j3 = jt.loc["Контроль < Ta < T1"], jt.loc["Контроль < НМИРМП < МИРМП"]
    axs[0].set_title(f"а) Стадия\nT1 — Ta: {c(s1.difference_z)} [{c(s1.CI95_low)}; {c(s1.CI95_high)}], p = {fp(s1.p)}\n"
                     f"МИРМП — НМИРМП*: {c(s3.difference_z)} [{c(s3.CI95_low)}; {c(s3.CI95_high)}], p = {fp(s3.p)}\n"
                     f"тренд контроль → НМИРМП → МИРМП: p {"< 0,001" if j3.p_permutation < 0.001 else "= " + fp(j3.p_permutation)}", loc="left", fontsize=7)
    axs[1].set_title(f"б) Степень\nHG — LG: {c(s2.difference_z)} [{c(s2.CI95_low)}; {c(s2.CI95_high)}], p = {fp(s2.p)}\n\n",
                     loc="left", fontsize=7)
    save(fig, dF / "Рис_1_пептидная_оценка")
    d1 = pd.DataFrame({"проба": study, "группа": meta.loc[study, "group"].map({"BC": "РМП", "Control": "контроль"}),
                       "стадия_v3": meta.loc[study, "stage_group"], "степень_v3": meta.loc[study, "grade_group"],
                       "пол": meta.loc[study, "sex"], "возраст": meta.loc[study, "age"],
                       "пептидная_оценка": score[study].round(4)})
    d1.to_csv(dF / "Рис_1_пептидная_оценка.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")

    # ---------------- Рис. 2
    fig, axs = plt.subplots(1, 3, figsize=(17 / 2.54, 6.5 / 2.54), gridspec_kw={"wspace": 0.35})
    rows = []
    for ax, (S, ttl) in zip(axs, [("S1", "а) T1 — Ta"), ("S2", "б) HG — LG"), ("S3", "в) МИРМП — НМИРМП*")]):
        r = pd.read_csv(dB / f"untargeted_{S}_all_compounds.csv")
        sig = r.q < 0.05
        ax.scatter(r.log2FC[~sig], -np.log10(r.p[~sig]), s=4, c="#bdbdbd", lw=0, rasterized=True)
        ax.scatter(r.log2FC[sig], -np.log10(r.p[sig]), s=8, c="#d94801", lw=0, label=f"q < 0,05 (n = {int(sig.sum())})")
        ax.axvline(0, color="k", lw=0.5)
        ax.axhline(-np.log10(0.05), color="k", lw=0.4, ls=":")
        n1, n0 = int(r.n_case.iloc[0]), int(r.n_ref.iloc[0])
        ax.set_title(f"{ttl}\n{n1} против {n0}; q < 0,05: {int(sig.sum())}; мин. q = {fp(r.q.min())}", loc="left", fontsize=7)
        ax.set_xlabel("log$_2$FC (модель с поправками)")
        comma_axis(ax)
        rows.append(r.assign(сравнение=S)[["сравнение", "compound", "name", "mz", "rt_min", "log2FC", "p", "q"]])
    axs[0].set_ylabel("−log$_{10}$ p")
    save(fig, dF / "Рис_2_вулканы")
    pd.concat(rows).to_csv(dF / "Рис_2_вулканы.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")

    # ---------------- Рис. 3
    cls = pd.read_csv(dB / "classification_S1_nested_cv.csv")
    fig, ax = plt.subplots(figsize=(8.5 / 2.54, 8 / 2.54))
    fpr = np.linspace(0, 1, 101)
    cur = {}
    for m, lab, col, key in [("panel", "панель (top-k)", "#08519c", "панель"), ("plsda", "PLS-DA", "#d94801", "PLS-DA"),
                             ("covariate", "пол + возраст", "#636363", "базовая")]:
        row = cls[cls.model.str.startswith(key)].iloc[0]
        f = max((out / "cache_classification").glob(f"classification_{m}_nperm{int(row.n_perm)}_*.pkl"), key=lambda x: x.stat().st_mtime)
        aucs, tprs, *_ = pickle.load(open(f, "rb"))
        tpr = tprs.mean(0)
        cur[lab] = tpr
        ax.plot(fpr, tpr, color=col, lw=1.2,
                label=f"{lab}: AUC {c(aucs.mean())} [{c(row['AUC_p2.5'])}–{c(row['AUC_p97.5'])}], p = {fp(row.perm_p)}")
    ax.plot([0, 1], [0, 1], ls=":", c="k", lw=0.7)
    ax.set_xlabel("1 − специфичность")
    ax.set_ylabel("Чувствительность")
    ax.set_title(f"T1 — Ta ({int(row.n_T1)} против {int(row.n_Ta)}): вложенная кросс-валидация 5 × 20, {int(row.n_perm)} перестановок", loc="left", fontsize=7)
    ax.legend(fontsize=6, frameon=False, loc="lower right")
    comma_axis(ax)
    save(fig, dF / "Рис_3_классификация_S1_ROC")
    pd.DataFrame({"1_минус_специфичность": fpr, **{k: v for k, v in cur.items()}}).round(4).to_csv(
        dF / "Рис_3_классификация_S1_ROC.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")
    (dF / "Подписи.txt").write_text(
        "Рисунок 1. «Пептидная» оценка (среднее z-оценок 54 пептидов; z по 104 пробам) по стадии (а) и степени (б) по "
        "гистологическим заключениям (группировка v3). Ящик — медиана и квартили, усы — 5–95-й процентили. Разности — "
        "коэффициент подгруппы в модели «оценка ~ подгруппа + пол + возраст + индекс экзогенных соединений» с 95 % ДИ; "
        "тренд — критерий Йонкхира–Терпстры, 10 000 перестановок. МИРМП — pT2–pT4 (n = 9); НМИРМП — Ta + T1. "
        "№ 63 исключён из сравнений стадии и степени; PUNLMP (n = 2), степень «неопределённая» и G2 (1973) не показаны.\n"
        "* МИРМП — НМИРМП (9 против 52) — поисковое сравнение; без проб № 78, 26, 106 различие не сохраняется "
        "(см. Block_B_tables.xlsx, лист «S3 устойчивость»).\n\n"
        "Рисунок 2. Ненаправленное сравнение подгрупп РМП (блок Б, 3 459 соединений без стероидов): log2FC — коэффициент "
        "подгруппы в модели log2 ~ подгруппа + пол + возраст + индекс; q — поправка Бенджамини–Хохберга. Пунктир — p = 0,05.\n\n"
        "Рисунок 3. ROC-кривые классификации T1 против Ta (вложенная кросс-валидация 5 × 20, внутренний подбор числа "
        "соединений панели или компонент PLS-DA; признаки отбираются внутри обучающего блока); в скобках — 2,5–97,5-й "
        "процентили AUC по повторам; p — перестановочный тест (1000 перестановок всей процедуры).\n", encoding="utf-8")
    print("готово:", dF)


if __name__ == "__main__":
    main()
