#!/usr/bin/env python3
"""Устойчивость результата mummichog (s107, РМП против контроля) к начальному значению генератора случайных чисел.
Повторяет шаг 7 run_all.py (те же признаки, p основной модели, исключение экспозиций) при SEED, SEED+1, …
    METAB_DATASET=s107 python sensitivity_mummichog_seeds.py --n 19
Результат: results_s107/tables/pathways_seed_sensitivity.csv (p и q метаболизма лейкотриенов, число путей с q < 0,05).
Время: около 2 мин на одно значение.
"""
import argparse
import os
import tempfile
from pathlib import Path

os.environ.setdefault("METAB_DATASET", "s107")
import pandas as pd

from pipeline import config as C, features, pathways, stats as st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=19)
    ap.add_argument("--pathway", default="Leukotriene metabolism")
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
    rf, _, _ = st.run_comparison(L.loc[study], meta, "BC_vs_Control", C.COMPARISONS["BC_vs_Control"],
                                 ft.loc[kept, "compound_category"])
    excl = list(ft.index[ft.kept & ft.compound_category.isin(features.EXPOSURE)])
    rows = []
    for s in range(C.SEED, C.SEED + a.n):
        with tempfile.TemporaryDirectory() as d:
            pw, _ = pathways.run(rf, info, "BC_vs_Control", Path(d) / "x", excl, s)
        r = pw[pw.pathway == a.pathway].iloc[0]
        rows.append({"seed": s, "p": r["p-value"], "q": r.q_BH, "n_pathways_q05": int((pw.q_BH < 0.05).sum())})
        print(rows[-1], flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(T / "pathways_seed_sensitivity.csv", index=False)
    print(f"{a.pathway}: q {d.q.min():.3f}–{d.q.max():.3f} (медиана {d.q.median():.3f}) по {len(d)} значениям")


if __name__ == "__main__":
    main()
