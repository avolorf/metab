#!/usr/bin/env python3
"""Полный расчёт этапа 1 (выборка s107: 104 пробы, РМП и контроль) — все шаги по порядку, одной командой.

    python run_s107_full.py --list          показать шаги
    python run_s107_full.py                 выполнить все шаги (около 4–5 ч, из них классификация ~1,5 ч)
    python run_s107_full.py --from 7        продолжить с шага 7
    python run_s107_full.py --only 9,10     выполнить только шаги 9 и 10
    python run_s107_full.py --skip-long     без двух долгих шагов (6 и 11): для пробного прогона

Каждый шаг пишет журнал в logs/. Если шаг завершился ошибкой, расчёт останавливается и показывает, какой файл журнала
открыть. Подробная инструкция — docs/Полная_инструкция_s107.md.
"""
import argparse
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PY = sys.executable
CLIN = "data/s107/s107_clinical_groups_v3.csv"

# (№, название, команда, рабочая папка, нужные файлы, необязательный шаг: причина пропуска, долгий)
STEPS = [
    (1, "Проверка исходных файлов", None, ".", [], None, False),
    (2, "Курация кандидатов: 30 маркеров табл. 20 отчёта и аннотации res_annotated_2 -> curation_s107/candidates_curated.csv",
     [PY, "-m", "curation_s107.build_candidates"], ".",
     ["data/s107/s107_table.csv", "data/s107/table_nastya.csv", "data/s107/res_annotated_2.csv"], None, False),
    (3, "Основная обработка: фильтры, коррекция серий, PQN, импутация, log2, объединение ионов, индекс, статистика, "
        "находки, модели, пути -> results_s107/",
     [PY, "run_all.py"], ".", ["data/s107/s107_table.csv", "metadata/metadata_s107.csv", "curation_s107/candidates_curated.csv"],
     None, False),
    (4, "Чувствительность к порогам объединения ионов -> results_s107/tables/sensitivity_grouping.csv",
     [PY, "sensitivity_grouping.py"], ".", ["results_s107/tables/processed_log2_matrix.csv"], None, False),
    (5, "Таблицы и рисунки отчёта этапа 1 -> report_s107/Tables_s107_v3.xlsx, FigureS107_*",
     [PY, "report_s107.py"], ".", ["results_s107/tables/stats_BC_vs_Control.csv", "data/s107/table_nastya.csv",
                                   "results/tables/stats_BC_vs_Control.csv"], None, False),
    (6, "Устойчивость mummichog к начальному значению генератора (19 значений, ~40 мин) -> pathways_seed_sensitivity.csv",
     [PY, "sensitivity_mummichog_seeds.py", "--n", "19"], ".", ["results_s107/tables/processed_log2_matrix.csv"], None, True),
    (7, "Проверка 14 соединений табл. 5 статьи ABC -> report_s107/abc_table5/",
     [PY, "report_s107/abc_table5_check.py"], ".", ["results_s107/tables/stats_BC_vs_Control.csv"],
     "data/abc/T1_ABC_markers_in_s107.xlsx", False),
    (8, "Рисунки 12 маркеров табл. 20 (104 пробы, PQN, log2) -> figures_markers/out_v3/, report_s107/FigureS107_5_markers",
     [PY, "figures_markers/plot_markers_v3.py"], ".", ["report_s107/Tables_s107_v3.xlsx"], None, False),
    (9, "Рисунок путей для главы (русские подписи) -> report_chapter_ru/figures/Рис_пути_mummichog_s107",
     [PY, "report_chapter_ru/fig_pathways_ru.py"], ".", ["results_s107/tables/pathways_appendix.csv"], None, False),
    (10, "Отчёт этапа 1 в Word -> report_s107/Report_s107_BC_cohort.docx (нужна программа pandoc)",
     ["pandoc", "Report_s107_BC_cohort.md", "-o", "Report_s107_BC_cohort.docx"], "report_s107",
     ["report_s107/Report_s107_BC_cohort.md"], "pandoc", False),
    (11, "Клинические подгруппы (v3): описание, блок А (стероиды), блок Б (ненаправленное сравнение, пептидная оценка), "
         "классификация T1 — Ta (1000 перестановок, ~1,5 ч) -> results_s107_clinical_v3/",
     [PY, "run_clinical_v3.py", "--clinical", str(ROOT / CLIN), "--peptide_list", "peptide_score_list.csv", "--n_perm", "1000"],
     "s107_clinical", [CLIN, "results_s107/tables/processed_log2_matrix.csv"], None, True),
    (12, "РМП — контроль без № 63 (анализ чувствительности) -> results_s107_clinical_v3/main_comparison/",
     [PY, "main_comparison_v3.py"], "s107_clinical", ["results_s107_clinical_v3/excluded_steroid_features_for_block_B.csv"],
     None, False),
    (13, "Проверка 28 соединений МИРМП — НМИРМП, таблица устойчивости, пептидная оценка и возраст -> clinical/S3_check/",
     [PY, "s3_compound_check.py", "--clinical", str(ROOT / CLIN)], "s107_clinical",
     [CLIN, "results_s107_clinical_v3/clinical/untargeted_S3_all_compounds.csv"], None, False),
    (14, "Рисунки 1–3 клинической статьи -> results_s107_clinical_v3/clinical/article_figures/",
     [PY, "article_figures_v3.py", "--clinical", str(ROOT / CLIN)], "s107_clinical",
     [CLIN, "results_s107_clinical_v3/clinical/peptide_score_S1_S2_models.csv"], None, False),
    (15, "Таблицы «было / стало» (только если есть прежний расчёт results_s107_clinical/)",
     [PY, "compare_v3.py", "--clinical", str(ROOT / CLIN)], "s107_clinical", [CLIN], "results_s107_clinical/steroids", False),
    (16, "Глава диссертации (нужна обработанная выборка s266: results/) -> report_chapter_ru/Глава_фреймворк_биомаркеры.docx",
     [PY, "report_chapter_ru/build_chapter.py"], ".", ["results_s107/tables/stats_BC_vs_Control.csv"],
     "results/tables/stats_BC_vs_Control.csv", False),
]

INPUTS = [  # (файл, обязателен, откуда взять)
    ("data/s107/s107_table.csv", True, "таблица признаков из экспорта MS-DIAL (шаг «Конвертировать экспорт» или исходный файл)"),
    ("data/s107/table_nastya.csv", True, "таблица 20 прежнего отчёта (30 маркеров)"),
    ("data/s107/res_annotated_2.csv", True, "аннотации прежней обработки"),
    ("data/s107/s107_clinical_groups_v3.csv", True, "клинические группы v3 (стадия и степень по гистологии)"),
    ("metadata/metadata_s107.csv", True, "входит в программу"),
    ("curation_s107/candidates_curated.csv", True, "входит в программу (шаг 2 создаёт заново)"),
    ("results/tables/stats_BC_vs_Control.csv", False, "результаты выборки s266 — для сверки (шаг 5) и главы (шаг 16): "
                                                       "сначала обработайте s266 (python metab.py run s266)"),
    ("data/abc/T1_ABC_markers_in_s107.xlsx", False, "таблица соединений статьи ABC — для шага 7"),
]


def say(s=""):
    print(s, flush=True)


def check_inputs():
    say("Исходные файлы:")
    ok = True
    for f, req, src in INPUTS:
        e = (ROOT / f).exists()
        say(f"  [{'есть' if e else ('НЕТ ' if req else 'нет ')}] {f} — {src}")
        ok &= e or not req
    say(f"  pandoc: {'есть' if shutil.which('pandoc') else 'нет (шаг 10 будет пропущен; docx можно собрать вручную)'}")
    return ok


def run_step(st):
    no, title, cmd, cwd, need, optional, _ = st
    say(f"\n{'=' * 70}\nШаг {no}. {title}")
    if cmd is None:
        if not check_inputs():
            raise SystemExit("Не хватает обязательных файлов (см. выше). Положите их в указанные папки и запустите снова.")
        return
    if optional:
        present = shutil.which(optional) if optional == "pandoc" else (ROOT / optional).exists()
        if not present:
            say(f"  пропущен: нет {optional}")
            return
    miss = [f for f in need if not (ROOT / f).exists()]
    if miss:
        raise SystemExit(f"  Нет файлов: {', '.join(miss)} — сначала выполните предыдущие шаги или положите файлы.")
    (ROOT / "logs").mkdir(exist_ok=True)
    log = ROOT / "logs" / f"{datetime.now():%Y-%m-%d_%H-%M-%S}_s107_step{no:02d}.log"
    env = dict(os.environ, METAB_DATASET="s107", PYTHONIOENCODING="utf-8", MPLBACKEND="Agg")
    env.pop("METAB_SETTINGS", None)
    say(f"  команда: {' '.join(cmd)}  (папка {cwd})\n  журнал: {log.relative_to(ROOT)}")
    t0 = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        p = subprocess.Popen(cmd, cwd=ROOT / cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             text=True, encoding="utf-8", errors="replace")
        for line in p.stdout:
            fh.write(line)
            if "findfont" not in line:
                sys.stdout.write("    " + line)
        p.wait()
    if p.returncode != 0:
        raise SystemExit(f"\nШаг {no} завершился ошибкой (код {p.returncode}). Откройте журнал {log.relative_to(ROOT)} — "
                         f"последние строки объясняют причину. После исправления: python run_s107_full.py --from {no}")
    say(f"  готово за {(time.time() - t0) / 60:.1f} мин")


def main():
    os.chdir(ROOT)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--from", dest="start", type=int, default=1)
    ap.add_argument("--to", type=int, default=len(STEPS))
    ap.add_argument("--only", default=None, help="номера шагов через запятую")
    ap.add_argument("--skip-long", action="store_true", help="пропустить долгие шаги 6 и 11")
    ap.add_argument("--n-perm", type=int, default=1000, help="перестановок в классификации (шаг 11); 1000 — как в расчёте")
    a = ap.parse_args()
    if a.list:
        for no, title, cmd, cwd, *_ in STEPS:
            say(f"{no:2d}. {title}\n    {'(проверка)' if cmd is None else ' '.join(cmd) + f'   [папка {cwd}]'}")
        return
    sel = [int(x) for x in a.only.split(",")] if a.only else list(range(a.start, a.to + 1))
    t0 = time.time()
    for st in STEPS:
        if st[0] in sel and not (a.skip_long and st[6]):
            if st[0] == 11:
                st = st[:2] + (st[2][:-1] + [str(a.n_perm)],) + st[3:]
            run_step(st)
    say(f"\nВсе выбранные шаги выполнены за {(time.time() - t0) / 60:.0f} мин.")


if __name__ == "__main__":
    main()
