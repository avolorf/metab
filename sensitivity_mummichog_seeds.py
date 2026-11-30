#!/usr/bin/env python3
"""Устойчивость результата mummichog к начальному значению генератора случайных чисел (любая выборка).
Повторяет шаг 7 run_all.py (те же признаки, p основной модели, исключение экспозиций) при SEED, SEED+1, … для каждого
сравнения. Для каждого сравнения отслеживаются пути с q < 0,05 при основном значении и путь с наименьшим p.

    METAB_DATASET=s107 python sensitivity_mummichog_seeds.py --n 19          # s107
    METAB_SETTINGS=datasets/ИМЯ.json python sensitivity_mummichog_seeds.py   # любая выборка
Результат: <OUT>/tables/pathways_seed_sensitivity.csv (сравнение, seed, путь, p, q) и
           <OUT>/tables/pathways_seed_summary.csv (диапазон q по значениям генератора).
Время: около 2 мин на одно значение и сравнение.
"""
import argparse
import tempfile
from pathlib import Path

import pandas as pd

from pipeline import config as C, features, pathways, stats as st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=19)
    a = ap.parse_args()
    T = Path(C.OUT) / "tables"
    Lf = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    info = Lf[["rt_min", "mz", "annotation", "annotation_conf"]]
    L = Lf.drop(columns=info.columns).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    meta["study"] = meta.study.astype(bool)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    ft["kept"] = ft.kept.astype(bool)
    study, kept = meta.index[meta.study], ft.index[ft.kept]
    excl = list(ft.index[ft.kept & ft.compound_category.isin(features.EXPOSURE)])
    base = pd.read_csv(T / "pathways_appendix.csv")
    rows = []
    comps = [n for n in C.COMPARISONS if n in set(base.comparison)]
    for k, name in enumerate(comps):
        rf, _, _ = st.run_comparison(L.loc[study], meta, name, C.COMPARISONS[name], ft.loc[kept, "compound_category"])
        b = base[base.comparison == name].sort_values("p-value")
        track = list(b.pathway[b.q_BH < 0.05]) or list(b.pathway.head(1))
        for s in range(C.SEED + k, C.SEED + k + a.n):
            with tempfile.TemporaryDirectory() as d:
                pw, _ = pathways.run(rf, info, name, Path(d) / "x", excl, s)
            for p in track:
                r = pw[pw.pathway == p]
                rows.append({"comparison": name, "seed": s, "pathway": p, "p": r["p-value"].iloc[0] if len(r) else float("nan"),
                             "q": r.q_BH.iloc[0] if len(r) else float("nan"), "n_pathways_q05": int((pw.q_BH < 0.05).sum())})
            print(f"{name}, seed {s}: " + "; ".join(f"{x['pathway']} q = {x['q']:.3f}" for x in rows[-len(track):]), flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(T / "pathways_seed_sensitivity.csv", index=False)
    sm = d.groupby(["comparison", "pathway"]).agg(n_seeds=("q", "size"), q_min=("q", "min"), q_median=("q", "median"),
                                                  q_max=("q", "max"), share_q05=("q", lambda x: (x < 0.05).mean())).reset_index()
    sm.to_csv(T / "pathways_seed_summary.csv", index=False)
    print(sm.to_string(index=False))


if __name__ == "__main__":
    main()
