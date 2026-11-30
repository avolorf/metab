#!/usr/bin/env python3
"""Весь код этапа 1 по порядку выполнения в одном документе: docs/Код_этапа1_по_порядку.md (и .docx при наличии pandoc).
    python tools/make_code_listing.py
"""
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORDER = [
    ("Запуск всех шагов", ["run_s107_full.py", "metab.py"]),
    ("Параметры обработки", ["pipeline/config.py"]),
    ("Шаг 2. Курация кандидатов", ["curation_s107/build_candidates.py"]),
    ("Шаг 3. Основная обработка", ["run_all.py", "pipeline/io.py", "pipeline/preprocess.py", "pipeline/features.py",
                                   "pipeline/stats.py", "pipeline/multivariate.py", "pipeline/annotate.py",
                                   "pipeline/replication.py", "pipeline/pathways.py", "pipeline/plots.py"]),
    ("Шаг 4. Чувствительность к порогам объединения ионов", ["sensitivity_grouping.py"]),
    ("Шаг 5. Таблицы и рисунки отчёта", ["report_s107.py"]),
    ("Шаг 6. Устойчивость mummichog", ["sensitivity_mummichog_seeds.py"]),
    ("Шаг 7. Проверка табл. 5 статьи ABC", ["report_s107/abc_table5_check.py"]),
    ("Шаг 8. Рисунки маркеров табл. 20", ["figures_markers/plot_markers_v3.py", "figures_markers/plot_markers.py"]),
    ("Шаг 9. Рисунок путей для главы", ["report_chapter_ru/fig_pathways_ru.py"]),
    ("Шаги 11–15. Клинические подгруппы (v3)", ["s107_clinical/prepare_matrix_results.py", "s107_clinical/run_clinical_v3.py",
                                                "s107_clinical/main_comparison_v3.py", "s107_clinical/s3_compound_check.py",
                                                "s107_clinical/article_figures_v3.py", "s107_clinical/compare_v3.py"]),
    ("Шаг 16. Глава", ["report_chapter_ru/build_chapter.py"]),
    ("Любая выборка: те же пункты (run_dataset_full.py)", ["run_dataset_full.py", "report_dataset.py", "subgroups.py",
                                                          "pipeline/subgroup_stats.py", "pipeline/figs_ru.py"]),
    ("Вспомогательные", ["tools/msdial_to_table.py", "rerun_stats_s107.py", "report_s107/abc_table5_update_stats.py"]),
]


def main():
    out = ROOT / "docs" / "Код_этапа1_по_порядку.md"
    lines = ["# Код обработки по порядку выполнения: этап 1 (s107) и любая выборка", "",
             "Порядок и назначение шагов — docs/Полная_инструкция_s107.md, раздел 6. Запуск всех шагов: python run_s107_full.py.", ""]
    n = 0
    for title, files in ORDER:
        lines += [f"## {title}", ""]
        for f in files:
            src = (ROOT / f).read_text(encoding="utf-8")
            n += src.count("\n")
            lines += [f"### {f}", "", "```python", src.rstrip(), "```", ""]
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"{out} — {n} строк кода")
    if shutil.which("pandoc"):
        subprocess.run(["pandoc", str(out), "-o", str(out.with_suffix(".docx"))], check=True)
        print(out.with_suffix(".docx"))


if __name__ == "__main__":
    main()
