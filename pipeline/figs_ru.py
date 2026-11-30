"""Общие функции рисунков на русском языке: десятичная запятая, q в виде «a × 10⁻ᵇ», ящичковые диаграммы с отметкой
необнаруженных значений, рисунок путей mummichog с переводом названий, сохранение TIFF (600 dpi, LZW) + PDF."""
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

RC = {"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 7.5,
      "axes.linewidth": 0.6, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False,
      "mathtext.fontset": "custom", "mathtext.rm": "sans", "mathtext.it": "sans:italic"}
PALETTE = ["#7f7f7f", "#2a5cb8", "#b5262b", "#2ca58d", "#e8673a", "#6a51a3", "#8c6d31", "#d6616b"]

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
RU.update({
    "Glycolysis and Gluconeogenesis": "Гликолиз и глюконеогенез", "Pentose phosphate pathway": "Пентозофосфатный путь",
    "Glutamate metabolism": "Метаболизм глутамата", "Aspartate and asparagine metabolism": "Метаболизм аспартата и аспарагина",
    "Methionine and cysteine metabolism": "Метаболизм метионина и цистеина", "Arginine and Proline Metabolism": "Метаболизм аргинина и пролина",
    "Valine, leucine and isoleucine degradation": "Распад валина, лейцина и изолейцина", "Butanoate metabolism": "Метаболизм бутаноата",
    "Propanoate metabolism": "Метаболизм пропаноата", "Galactose metabolism": "Метаболизм галактозы",
    "Fructose and mannose metabolism": "Метаболизм фруктозы и маннозы", "Starch and Sucrose Metabolism": "Метаболизм крахмала и сахарозы",
    "Pyruvate Metabolism": "Метаболизм пирувата", "Phosphatidylinositol phosphate metabolism": "Метаболизм фосфатидилинозитолфосфатов",
    "Glycosphingolipid metabolism": "Метаболизм гликосфинголипидов", "Glycosphingolipid biosynthesis - globoseries": "Биосинтез гликосфинголипидов (глобосерия)",
    "Sphingolipid metabolism": "Метаболизм сфинголипидов", "Squalene and cholesterol biosynthesis": "Биосинтез сквалена и холестерина",
    "Fatty acid activation": "Активация жирных кислот", "De novo fatty acid biosynthesis": "Синтез жирных кислот de novo",
    "Di-unsaturated fatty acid beta-oxidation": "β-окисление диненасыщенных жирных кислот", "Saturated fatty acids beta-oxidation": "β-окисление насыщенных жирных кислот",
    "Omega-6 fatty acid metabolism": "Метаболизм омега-6 жирных кислот", "Vitamin B3 (nicotinate and nicotinamide) metabolism": "Метаболизм витамина B3 (никотината и никотинамида)",
    "Vitamin B6 (pyridoxine) metabolism": "Метаболизм витамина B6 (пиридоксина)", "Vitamin B9 (folate) metabolism": "Метаболизм витамина B9 (фолата)",
    "Vitamin B5 - CoA biosynthesis from pantothenate": "Биосинтез КоА из пантотената (витамин B5)", "Vitamin B12 (cyanocobalamin) metabolism": "Метаболизм витамина B12",
    "Vitamin H (biotin) metabolism": "Метаболизм биотина", "Vitamin B1 (thiamin) metabolism": "Метаболизм витамина B1 (тиамина)",
    "Vitamin B2 (riboflavin) metabolism": "Метаболизм витамина B2 (рибофлавина)", "Vitamin C (ascorbate) metabolism": "Метаболизм витамина C (аскорбата)",
    "Vitamin K metabolism": "Метаболизм витамина K", "Heme biosynthesis": "Биосинтез гема", "Porphyrin metabolism": "Метаболизм порфиринов",
    "Drug metabolism - cytochrome P450": "Метаболизм лекарств (цитохром P450)", "Xenobiotics metabolism": "Метаболизм ксенобиотиков",
    "Glutathione Metabolism": "Метаболизм глутатиона", "Beta-Alanine metabolism": "Метаболизм β-аланина", "Selenoamino acid metabolism": "Метаболизм селеноаминокислот",
    "Hexose phosphorylation": "Фосфорилирование гексоз", "Aminosugars metabolism": "Метаболизм аминосахаров", "N-Glycan Degradation": "Распад N-гликанов",
    "Keratan sulfate degradation": "Распад кератансульфата", "Chondroitin sulfate degradation": "Распад хондроитинсульфата",
    "Heparan sulfate degradation": "Распад гепарансульфата", "Dimethyl-branched-chain fatty acid mitochondrial beta-oxidation": "Митохондриальное β-окисление разветвлённых жирных кислот",
    "Androgen and estrogen biosynthesis and metabolism": "Биосинтез и метаболизм андрогенов и эстрогенов", "Prostaglandin formation from dihomo gama-linoleic acid": "Образование простагландинов из дигомо-γ-линоленовой кислоты",
    "Glycerophospholipid metabolism": "Метаболизм глицерофосфолипидов", "Nitrogen metabolism": "Метаболизм азота",
    "Phosphatidylinositol phosphate metabolism": "Метаболизм фосфатидилинозитолфосфатов", "Linoleate metabolism": "Метаболизм линолевой кислоты",
})


def comma(x, d=2):
    return f"{x:.{d}f}".replace(".", ",").replace("-", "−")


def fmt_q(q):
    if not np.isfinite(q):
        return "н/д"
    if q >= 0.001:
        return comma(q, 3)
    m, e = f"{q:.1e}".split("e")
    return f"{m.replace('.', ',')} × 10$^{{{int(e)}}}$"


def comma_axis(ax, x=False, y=True):
    f = FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",").replace("-", "−"))
    if x:
        ax.xaxis.set_major_formatter(f)
    if y:
        ax.yaxis.set_major_formatter(f)


def save(fig, path, png=False):
    fig.savefig(f"{path}.tif", dpi=600, bbox_inches="tight", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(f"{path}.pdf", bbox_inches="tight")
    if png:
        fig.savefig(f"{path}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def boxpanel(ax, values, detected, groups, title, seed=0, ylab="log$_2$ интенсивности (PQN)", wrap=44, fontsize=8):
    """values, detected — Series по пробам; groups — список (подпись, список проб, цвет)."""
    for i, (lab, ids, col) in enumerate(groups):
        v, d = values[ids].to_numpy(), detected[ids].to_numpy().astype(bool)
        ax.boxplot(v, positions=[i], widths=0.5, showfliers=False, patch_artist=True, whis=(5, 95),
                   boxprops=dict(facecolor=col, alpha=0.25, edgecolor=col, lw=0.8), medianprops=dict(color=col, lw=1.6),
                   whiskerprops=dict(color=col, lw=0.8), capprops=dict(color=col, lw=0.8))
        xj = np.random.RandomState(seed * 10 + i).normal(i, 0.08, len(v))
        ax.scatter(xj[d], v[d], s=8, c=col, alpha=0.8, lw=0.3, edgecolors="white", zorder=3)
        ax.scatter(xj[~d], v[~d], s=8, facecolors="none", edgecolors=col, lw=0.6, alpha=0.8, zorder=3)
    ax.set_xticks(range(len(groups)), [f"{lab}\n(n = {len(ids)})" for lab, ids, _ in groups])
    ax.set_xlim(-0.6, len(groups) - 0.4)
    comma_axis(ax)
    ax.set_ylabel(ylab)
    ax.set_title("\n".join(textwrap.wrap(title.split("\n")[0], wrap)) + ("\n" + "\n".join(title.split("\n")[1:]) if "\n" in title else ""),
                 fontsize=fontsize, loc="left")


def pathways_figure(pw, path, top=15, title=None):
    """Рисунок путей mummichog: русские названия (если перевода нет — исходное название), десятичная запятая."""
    pw = pw.sort_values("p-value").head(top).iloc[::-1]
    plt.rcParams.update(RC)
    plt.rcParams["font.size"] = 8
    fig, ax = plt.subplots(figsize=(16.5 / 2.54, (0.42 * len(pw) + 1.2) * 0.95))
    col = ["#d7301f" if q < 0.05 else ("#fdae6b" if p < 0.05 else "#bdbdbd") for p, q in zip(pw["p-value"], pw.q_BH)]
    y = np.arange(len(pw))
    v = -np.log10(pw["p-value"].to_numpy())
    ax.barh(y, v, color=col, height=0.7)
    ax.set_yticks(y, [f"{RU.get(p, p)} ({a}/{b})" for p, a, b in zip(pw.pathway, pw.overlap_size, pw.pathway_size)])
    ax.axvline(-np.log10(0.05), ls="--", c="k", lw=0.6)
    for yi, vi, q in zip(y, v, pw.q_BH):
        if q < 0.05:
            ax.text(vi + 0.05, yi, f"q = {comma(q, 3)}", va="center", fontsize=7)
    ax.set_xlabel("−log₁₀ p (mummichog)")
    comma_axis(ax, x=True, y=False)
    ax.set_xlim(0, max(v.max() * 1.18, 1.5))
    if title:
        ax.set_title(title, loc="left", fontsize=8)
    ax.legend(handles=[Patch(color="#d7301f", label="q < 0,05 (поправка Бенджамини–Хохберга)"),
                       Patch(color="#fdae6b", label="p < 0,05, q ≥ 0,05"), Patch(color="#bdbdbd", label="p ≥ 0,05")],
              loc="lower right", fontsize=7, frameon=False)
    for ext in ("png", "tif", "svg", "pdf"):
        fig.savefig(f"{path}.{ext}", dpi=600 if ext in ("png", "tif") else None, bbox_inches="tight",
                    **({"pil_kwargs": {"compression": "tiff_lzw"}} if ext == "tif" else {}))
    plt.close(fig)
    return [p for p in pw.pathway if p not in RU]
