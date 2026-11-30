#!/usr/bin/env python3
"""Маркеры таблицы 20 отчёта первого этапа, удовлетворившие всем критериям отбора в переобработке s107 (v3):
№ 2, 7, 8, 9, 10, 13, 18, 19, 22, 26/28 (один признак — один рисунок), 27, 30 — 12 рисунков.

Выборка — 104 пробы основного расчёта (64 РМП / 40 контроль; № 32, 54, 105 исключены; № 63 — пробирка 81T,
48 лет, в группе РМП). Значения — log2-интенсивности после коррекции серий по QC и нормализации PQN
(results_s107/tables/processed_log2_matrix.csv), как в основном расчёте; открытые символы — значения, не обнаруженные
MS-DIAL и заполненные ½ минимума признака. На панели — m/z и время удерживания признака, q модели с поправками
(results_s107/tables/stats_BC_vs_Control.csv, версия v3).

    python figures_markers/plot_markers_v3.py
Результат: figures_markers/out_v3/Маркер_№NN.{tif,pdf,csv}; сводный рисунок для отчёта — report_s107/FigureS107_5_markers.{png,pdf}
"""
import importlib.util
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter

ROOT = Path(__file__).resolve().parents[1]
T = ROOT / "results_s107" / "tables"
OUT = Path(__file__).parent / "out_v3"
REP = ROOT / "report_s107"
spec = importlib.util.spec_from_file_location("pm", Path(__file__).parent / "plot_markers.py")
pm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pm)
RU, FIX = pm.RU, pm.FIX
COL = {"BC": "#2a5cb8", "Control": "#b5262b"}
DARK = {"BC": "#1d3f80", "Control": "#7e1a1e"}
BOX = {"BC": "#dbe6f5", "Control": "#f5dcda"}
LAB = {"BC": "РМП", "Control": "Контроль"}
NAMES = {**{i + 1: n for i, n in enumerate(RU)}, **FIX,
         26: "Глюкуронид дигидроксиоктадеценовой кислоты (в отчёте — № 26 и № 28, один признак)"}
SAMPLE_NOTE = ("104 пробы: РМП n = 64 (№ 63 — пробирка 81T, 48 лет), контроль n = 40; № 32, 54, 105 исключены")
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5, "axes.linewidth": 0.6, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic"})


def comma(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


def fmt_q(q):
    if q >= 0.001:
        return comma(q, 3)
    m, e = f"{q:.1e}".split("e")
    return f"{m.replace('.', ',')} × 10$^{{{int(e)}}}$"


def load():
    Lf = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    L = Lf.drop(columns=["rt_min", "mz", "annotation", "annotation_conf"]).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    study = meta.index[meta.study.astype(bool)]
    ft = pd.read_csv(T / "features.csv", index_col=0)
    st = pd.read_csv(T / "stats_BC_vs_Control.csv", index_col=0)
    # не обнаружено = импутированное значение (одинаковый минимум признака по пробам и QC)
    ana = list(study) + list(meta.index[meta.kind == "QC"])
    imp = (L.loc[ana] == L.loc[ana].min()) & (ft.loc[L.columns, ["imputed_Control", "imputed_BC"]].fillna(0).sum(axis=1) > 0)
    rep = pd.read_csv(T / "replication_markers.csv").sort_values("q_model").drop_duplicates("marker")
    t1 = pd.read_excel(REP / "Tables_s107_v3.xlsx", sheet_name="T1_report_markers_in_s107")
    no = dict(zip(t1["Compound (report)"], t1["No. (report Table 20)"]))
    rep["no"] = rep.marker.map(no)
    rep = rep[rep.finding_this_study.astype(bool)].sort_values("no")
    items, seen = [], set()
    for _, r in rep.iterrows():
        f = r.feature
        if f in seen:                       # № 26 и № 28 — один признак
            continue
        seen.add(f)
        nos = [int(x) for x in rep.no[rep.feature == f]]
        rp = ft.loc[f, "representative"]
        items.append(dict(nos=nos, feature=f, rep=rp, mz=ft.loc[f, "mz"], rt=ft.loc[f, "rt_min"], q=st.loc[rp, "q_model"],
                          log2fc=st.loc[rp, "beta_model"], auc=st.loc[rp, "AUC"], category=st.loc[rp, "compound_category"]))
    return L.loc[study], meta.loc[study], (~imp).loc[study], items


def panel(ax, L, meta, det, it, compact=False):
    f = it["feature"]
    for i, g in enumerate(["BC", "Control"]):
        idx = meta.index[meta.group == g]
        v, d = L.loc[idx, f].to_numpy(), det.loc[idx, f].to_numpy()
        ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, patch_artist=True, whis=(5, 95),
                   boxprops=dict(facecolor=BOX[g], edgecolor=COL[g], lw=0.8), medianprops=dict(color=DARK[g], lw=1.6),
                   whiskerprops=dict(color=COL[g], lw=0.8), capprops=dict(color=COL[g], lw=0.8))
        xj = np.random.RandomState(it["nos"][0] * 10 + i).normal(i, 0.08, len(v))
        ax.scatter(xj[d], v[d], s=8, c=COL[g], alpha=0.75, lw=0.3, edgecolors="white", zorder=3)
        ax.scatter(xj[~d], v[~d], s=8, facecolors="none", edgecolors=COL[g], lw=0.6, alpha=0.8, zorder=3)
    ax.set_xticks([0, 1], [f"РМП\n(n = {int((meta.group == 'BC').sum())})", f"Контроль\n(n = {int((meta.group == 'Control').sum())})"])
    ax.set_xlim(-0.6, 1.6)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: comma(x, 0) if float(x).is_integer() else comma(x, 1)))
    ax.set_ylabel("log$_2$ интенсивности (PQN)")
    nos = "/".join(str(n) for n in it["nos"])
    nm = NAMES[it["nos"][0]] + ("" if it["category"] == "endogenous" else "*")
    import textwrap
    w = 30 if compact else 46
    head = "\n".join(textwrap.wrap(f"№ {nos}. {nm}", w))
    ax.set_title(head + f"\n$m/z$ {comma(it['mz'], 4)} · {comma(it['rt'], 2)} мин\nq = {fmt_q(it['q'])}",
                 fontsize=6.5 if compact else 8, loc="left")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    L, meta, det, items = load()
    assert len(items) == 12 and len(meta) == 104 and (meta.group == "BC").sum() == 64
    assert meta.loc["63", "group"] == "BC" and meta.loc["63", "age"] == 48
    rows = []
    for it in items:
        tag = "_".join(f"{n:02d}" for n in it["nos"])
        fig, ax = plt.subplots(figsize=(7 / 2.54, 7.5 / 2.54))
        panel(ax, L, meta, det, it)
        fig.text(0.01, -0.02, SAMPLE_NOTE + "\nоткрытые символы — не обнаружено (½ минимума); * название по табл. 20 отчёта, "
                 "по данным не подтверждено", fontsize=5.2, va="top", wrap=True)
        for ext in ("tif", "pdf"):
            fig.savefig(OUT / f"Маркер_№{tag}.{ext}", dpi=600, bbox_inches="tight",
                        **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tif" else {}))
        plt.close(fig)
        d = pd.DataFrame({"проба": meta.index, "группа": meta.group.map(LAB), "код": meta.get("code"), "пол": meta.sex,
                          "возраст": meta.age, "log2_интенсивность_PQN": L[it["feature"]].round(4),
                          "обнаружено_MS-DIAL": det[it["feature"]]})
        hdr = pd.DataFrame({"проба": [f"# № {'/'.join(map(str, it['nos']))}; признак {it['feature']}; m/z {it['mz']:.4f}; "
                                      f"RT {it['rt']:.3f} мин; log2FC (модель) {it['log2fc']:.3f}; q {it['q']:.3g}; AUC {it['auc']:.3f}"]})
        pd.concat([hdr, d]).to_csv(OUT / f"Маркер_№{tag}.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")
        rows.append({"№": "/".join(map(str, it["nos"])), "название": NAMES[it["nos"][0]], "признак": it["feature"],
                     "m/z": it["mz"], "RT, мин": it["rt"], "log2FC": it["log2fc"], "q": it["q"], "AUC": it["auc"],
                     "категория": it["category"]})
    pd.DataFrame(rows).to_csv(OUT / "Маркеры_сводка.csv", index=False, encoding="utf-8-sig", sep=";", decimal=",")
    # сводный рисунок для отчёта по этапу 1
    fig, axs = plt.subplots(4, 3, figsize=(17 / 2.54, 30 / 2.54), gridspec_kw={"hspace": 1.05, "wspace": 0.45})
    for k, (ax, it) in enumerate(zip(axs.flat, items)):
        panel(ax, L, meta, det, it, compact=True)
        if k % 3:
            ax.set_ylabel("")
    for ext in ("png", "pdf"):
        fig.savefig(REP / f"FigureS107_5_markers.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    main()
