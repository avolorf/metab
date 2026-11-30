#!/usr/bin/env python3
"""Рисунок путей (mummichog, этап 1, s107: РМП против контроля) для главы: русские подписи, десятичная запятая.

    python report_chapter_ru/fig_pathways_ru.py      # после run_all.py / rerun_stats_s107.py
Результат: report_chapter_ru/figures/Рис_пути_mummichog_s107.{png,tif,svg,pdf}
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "results_s107" / "tables" / "pathways_appendix.csv"
OUT = ROOT / "report_chapter_ru" / "figures" / "Рис_пути_mummichog_s107"
TOP = 15

RU = {
    "Leukotriene metabolism": "Метаболизм лейкотриенов",
    "TCA cycle": "Цикл трикарбоновых кислот",
    "Electron transport chain": "Электрон-транспортная цепь",
    "Fatty acid oxidation": "Окисление жирных кислот",
    "D4&E4-neuroprostanes formation": "Образование D4- и E4-нейропростанов",
    "Tryptophan metabolism": "Метаболизм триптофана",
    "Lysine metabolism": "Метаболизм лизина",
    "Vitamin A (retinol) metabolism": "Метаболизм витамина A (ретинола)",
    "Putative anti-Inflammatory metabolites formation from EPA": "Образование противовоспалительных метаболитов из ЭПК",
    "Lipoate metabolism": "Метаболизм липоевой кислоты",
    "Prostaglandin formation from dihomo gama-linoleic acid": "Образование простагландинов из дигомо-γ-линоленовой кислоты",
    "Linoleate metabolism": "Метаболизм линолевой кислоты",
    "C21-steroid hormone biosynthesis and metabolism": "Биосинтез и метаболизм C21-стероидных гормонов",
    "Pyrimidine metabolism": "Метаболизм пиримидинов",
    "Vitamin D3 (cholecalciferol) metabolism": "Метаболизм витамина D3 (холекальциферола)",
    "Fatty Acid Metabolism": "Метаболизм жирных кислот",
    "Ubiquinone Biosynthesis": "Биосинтез убихинона",
    "Prostaglandin formation from arachidonate": "Образование простагландинов из арахидоновой кислоты",
    "Glycerophospholipid metabolism": "Метаболизм глицерофосфолипидов",
    "Omega-3 fatty acid metabolism": "Метаболизм омега-3 жирных кислот",
    "Arachidonic acid metabolism": "Метаболизм арахидоновой кислоты",
    "Bile acid biosynthesis": "Биосинтез желчных кислот",
    "Androgen and estrogen biosynthesis and metabolism": "Биосинтез и метаболизм андрогенов и эстрогенов",
    "Urea cycle/amino group metabolism": "Цикл мочевины, метаболизм аминогрупп",
    "Tyrosine metabolism": "Метаболизм тирозина",
    "Histidine metabolism": "Метаболизм гистидина",
    "Purine metabolism": "Метаболизм пуринов",
    "Carnitine shuttle": "Карнитиновый челнок",
    "Vitamin E metabolism": "Метаболизм витамина E",
    "Glycine, serine, alanine and threonine metabolism": "Метаболизм глицина, серина, аланина и треонина",
}


def comma(x, d=2):
    return f"{x:.{d}f}".replace(".", ",")


def main():
    pw = pd.read_csv(SRC).sort_values("p-value").head(TOP).iloc[::-1]
    miss = [p for p in pw.pathway if p not in RU]
    if miss:
        raise SystemExit(f"нет перевода: {miss}")
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8})
    fig, ax = plt.subplots(figsize=(16.5 / 2.54, (0.42 * len(pw) + 1.2) / 1.0 * 0.95))
    col = ["#d7301f" if q < 0.05 else ("#fdae6b" if p < 0.05 else "#bdbdbd") for p, q in zip(pw["p-value"], pw.q_BH)]
    y = np.arange(len(pw))
    v = -np.log10(pw["p-value"].to_numpy())
    ax.barh(y, v, color=col, height=0.7)
    ax.set_yticks(y, [f"{RU[p]} ({a}/{b})" for p, a, b in zip(pw.pathway, pw.overlap_size, pw.pathway_size)])
    ax.axvline(-np.log10(0.05), ls="--", c="k", lw=0.6)
    for yi, vi, q in zip(y, v, pw.q_BH):
        if q < 0.05:
            ax.text(vi + 0.05, yi, f"q = {comma(q, 3)}", va="center", fontsize=7)
    ax.set_xlabel("−log₁₀ p (mummichog)")
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: comma(x, 1)))
    ax.set_xlim(0, v.max() * 1.18)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Patch(color="#d7301f", label="q < 0,05 (поправка Бенджамини–Хохберга)"),
                       Patch(color="#fdae6b", label="p < 0,05, q ≥ 0,05"), Patch(color="#bdbdbd", label="p ≥ 0,05")],
              loc="lower right", fontsize=7, frameon=False)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "tif", "svg", "pdf"):
        fig.savefig(f"{OUT}.{ext}", dpi=600 if ext in ("png", "tif") else None, bbox_inches="tight",
                    **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tif" else {}))
    plt.close(fig)
    print(f"{OUT}.png; лейкотриены: p = {pw['p-value'].iloc[-1]:.2g}, q = {pw.q_BH.iloc[-1]:.3f}")


if __name__ == "__main__":
    main()
