"""Матрица соединений s107 из сохранённых результатов основного анализа (без исходной таблицы MS-DIAL).

То же, что prepare_matrix.build(), но данные берутся из results_s107/tables основного анализа (ветка
claude/metabolomics-hplc-ms-processing-ktvooo, версия v3: возраст № 63 — 48 лет):
  processed_log2_matrix.csv — матрица после фильтров, коррекции серий, PQN, импутации ½ минимума и log2 (пробы и QC);
  samples.csv               — метаданные проб и индекс экзогенного сигнала;
  features.csv              — фильтры, объединение ионов в соединения (представитель, ионы), категории.
Проверка та же, что в prepare_matrix: число признаков на каждом шаге и основное сравнение РМП vs контроль
(918 соединений с q < 0.05, 580 находок) должны совпасть, иначе расчёт останавливается.
Папка основного анализа — та, в которой лежит s107_clinical/ (или переменная S107_PIPELINE).
"""
import os
import sys
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]           # папка программы (в ней pipeline/ и results_s107/)
PIPE = Path(os.environ.get("S107_PIPELINE", _ROOT if (_ROOT / "pipeline").exists() else _ROOT.parent / "metab")).resolve()
if not (PIPE / "pipeline" / "config.py").exists() or not (PIPE / "results_s107" / "tables").exists():
    sys.exit(f"S107_PIPELINE={PIPE}: нет pipeline/ или results_s107/tables основного анализа")
os.environ["METAB_DATASET"] = "s107"
os.chdir(PIPE)
sys.path.insert(0, str(PIPE))

import numpy as np                                   # noqa: E402
import pandas as pd                                  # noqa: E402

from pipeline import config as C, features, stats as st   # noqa: E402

EXPECTED = {"features": 12930, "after_detection": 5887, "after_rsd": 4730, "compounds": 3603,
            "study": 104, "q_model": 918, "findings": 580}
T = PIPE / "results_s107" / "tables"


def load():
    L = pd.read_csv(T / "processed_log2_matrix.csv", index_col=0)
    info = L[["rt_min", "mz", "annotation", "annotation_conf"]].copy()
    info["annotation"] = info.annotation.fillna("").astype(str)
    L = L.drop(columns=["rt_min", "mz", "annotation", "annotation_conf"]).T.astype(float)
    L.index = L.index.astype(str)
    meta = pd.read_csv(T / "samples.csv", index_col=0)
    meta.index = meta.index.astype(str)
    meta["study"] = meta.study.astype(bool)
    meta["include"] = meta.include.fillna(0).astype(int)
    ft = pd.read_csv(T / "features.csv", index_col=0)
    return L, info, meta, ft


def _git_head():
    import subprocess
    try:
        return subprocess.run(["git", "-C", str(PIPE), "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "нет git"
    except OSError:
        return "нет git"


def build(log=print, exclude_samples=()):
    """exclude_samples: пробы, исключаемые из анализа (матрица, объединение ионов и индекс — как в основном анализе)."""
    np.random.seed(C.SEED)
    L, info, meta, ft = load()
    study = meta.index[meta.study]
    kept = ft.index[ft.kept.astype(bool)]
    if list(kept) != list(L.columns):
        raise SystemExit("features.csv и processed_log2_matrix.csv не согласованы")
    groups = ft.loc[kept, ["representative", "compound", "n_ions", "ion_relations", "is_representative"]].copy()
    groups["is_representative"] = groups.is_representative.astype(bool)
    groups["rt_min"], groups["mz"] = info.rt_min, info.mz
    reps = groups.index[groups.is_representative]
    cats = ft.loc[kept, ["category", "compound_category"]].copy()
    cats.insert(0, "compound", groups.compound)
    names = features.display_name(info, cats.category)
    comp_cat = cats.loc[reps, "compound_category"]
    series = pd.read_csv(T / "contaminant_series.csv", index_col=0)
    cur = pd.read_csv(C.CURATION)
    cur["feature"] = [next(iter(info[((info.mz - r.mz).abs() < 0.002) & ((info.rt_min - r.rt_min).abs() < 0.02)].index), None)
                      for _, r in cur.iterrows()]
    spec = C.COMPARISONS["BC_vs_Control"]
    main, inf, _ = st.run_comparison(L.loc[study, reps], meta, "BC_vs_Control", spec, comp_cat)
    got = {"features": len(ft), "after_detection": int(ft.pass_detection.astype(bool).sum()), "after_rsd": L.shape[1],
           "compounds": len(reps), "study": len(study), "q_model": inf["n_q_model"], "findings": inf["n_findings"]}
    check = pd.DataFrame({"expected": EXPECTED, "reproduced": got})
    check["match"] = check.expected == check.reproduced
    log("Матрица из сохранённых результатов основного анализа s107 (results_s107/tables):")
    log(check.to_string())
    if not check.match.all():
        raise SystemExit("Матрица не совпадает с основным анализом s107 — расчёт остановлен")
    return dict(L=L, Lrep=L.loc[study, reps], meta=meta, info=info, groups=groups, reps=reps, names=names,
                cats=cats, comp_cat=comp_cat, main=main, cur=cur, series=series, check=check,
                pipeline_commit=_git_head() + " (results_s107/tables)")


if __name__ == "__main__":
    build()
