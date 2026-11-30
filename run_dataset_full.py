#!/usr/bin/env python3
"""Полная обработка ЛЮБОЙ выборки по тем же пунктам, что этап 1 (s107), — одной командой.

    python run_dataset_full.py ИМЯ --export ЭКСПОРТ_MS-DIAL.txt       первый запуск: подготовка из экспорта MS-DIAL
    python run_dataset_full.py ИМЯ --table ТАБЛИЦА.csv               или из готовой таблицы (Sample, Group, признаки)
    python run_dataset_full.py ИМЯ                                   все шаги (после заполнения метаданных)
    python run_dataset_full.py ИМЯ --list | --from 4 | --only 6 | --skip-long

Шаги:
  1. проверка файлов и метаданных;
  2. подготовка выборки (если её ещё нет): таблица, заготовка метаданных metadata/metadata_ИМЯ.csv, настройки
     datasets/ИМЯ.json, курация curation_ИМЯ/ — после этого шага нужно заполнить пол и возраст и запустить снова;
  3. основная обработка (run_all.py): фильтры, коррекция серий по QC, PQN, импутация, log2, объединение ионов, индекс
     экзогенных соединений, модель с поправками, находки, классификация, пути, рисунки -> results_ИМЯ/;
  4. чувствительность к порогам объединения ионов;
  5. устойчивость mummichog к начальному значению генератора (долгий шаг);
  6. отчёт: текст с числами, таблицы, рисунки находок, маркеров из списка и путей -> results_ИМЯ/report/;
  7. сравнение подгрупп (если есть datasets/ИМЯ_subgroups.json; пример — examples/ПРИМЕР_subgroups.json)
     -> results_ИМЯ/subgroups/ (долгий шаг, если задана классификация).
Журналы — в logs/. Инструкция — docs/Инструкция_любая_выборка.md.
"""
import argparse
import os
import shutil
import subprocess
import sys
import time
from datetime import datetime
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent
PY = sys.executable


def say(s=""):
    print(s, flush=True)


def steps(name, a):
    js = f"datasets/{name}.json"
    sub = f"datasets/{name}_subgroups.json"
    prep = [PY, "metab.py", "new", name] + (["--export", a.export] if a.export else ["--table", a.table] if a.table else []) \
        + (["--control", a.control] if a.control else []) + (["--sample-pattern", a.sample_pattern] if a.sample_pattern else []) \
        + (["--qc-every", str(a.qc_every)] if a.qc_every else []) + (["--batches", a.batches] if a.batches else [])
    return [
        (1, "Проверка файлов и метаданных", "check", False),
        (2, "Подготовка выборки: таблица, заготовка метаданных, настройки, курация", prep, False),
        (3, f"Основная обработка (run_all.py) -> results_{name}/", [PY, "run_all.py", "--out", f"results_{name}"], False),
        (4, "Чувствительность к порогам объединения ионов -> tables/sensitivity_grouping.csv", [PY, "sensitivity_grouping.py"], False),
        (5, f"Устойчивость mummichog ({a.seeds} значений генератора; ~2 мин на значение и сравнение)",
         [PY, "sensitivity_mummichog_seeds.py", "--n", str(a.seeds)], True),
        (6, f"Отчёт, таблицы и рисунки -> results_{name}/report/", [PY, "report_dataset.py", "--top", str(a.top)], False),
        (7, f"Сравнение подгрупп ({sub}) -> results_{name}/subgroups/",
         [PY, "subgroups.py", "--config", sub] + (["--n-perm", str(a.n_perm)] if a.n_perm else []), True),
    ]


def check(name, a):
    js, md = ROOT / "datasets" / f"{name}.json", ROOT / "metadata" / f"metadata_{name}.csv"
    if not js.exists():
        if not (a.export or a.table):
            raise SystemExit(f"Выборки {name} ещё нет. Первый запуск: python run_dataset_full.py {name} --export ЭКСПОРТ.txt "
                             "(или --table ТАБЛИЦА.csv)")
        say(f"  datasets/{name}.json нет — будет выполнена подготовка (шаг 2)")
        return "prepare"
    m = pd.read_csv(md, dtype=str)
    inc = m[m.include.astype(str).str.strip() == "1"]
    bad_sex = inc[~inc.sex.fillna("").str.strip().str.upper().isin(["M", "F", "М", "Ж"])]
    bad_age = inc[pd.to_numeric(inc.age, errors="coerce").isna()]
    say(f"  metadata/{md.name}: включено проб {len(inc)}; группы: "
        + ", ".join(f"{g} {n}" for g, n in inc.group.value_counts().items()))
    if len(bad_sex) or len(bad_age):
        raise SystemExit(f"  В metadata/{md.name} не заполнены пол (M/F) у {len(bad_sex)} и возраст у {len(bad_age)} проб "
                         f"(например: {', '.join((bad_sex.sample.tolist() + bad_age.sample.tolist())[:8])}). "
                         "Заполните их (или поставьте include = 0 и укажите exclude_reason) и запустите снова.")
    sub = ROOT / "datasets" / f"{name}_subgroups.json"
    say(f"  сравнение подгрупп: {'есть ' + str(sub.relative_to(ROOT)) if sub.exists() else 'нет файла настроек — шаг 7 пропускается'}")
    say(f"  pandoc: {'есть' if shutil.which('pandoc') else 'нет (отчёт будет только в .md)'}")
    return "ok"


def run(no, title, cmd, name):
    say(f"\n{'=' * 70}\nШаг {no}. {title}")
    (ROOT / "logs").mkdir(exist_ok=True)
    log = ROOT / "logs" / f"{datetime.now():%Y-%m-%d_%H-%M-%S}_{name}_step{no:02d}.log"
    env = dict(os.environ, PYTHONIOENCODING="utf-8", MPLBACKEND="Agg", METAB_DATASET=name,
               METAB_SETTINGS=str(ROOT / "datasets" / f"{name}.json"))
    if no == 2:
        env.pop("METAB_SETTINGS")
    say(f"  команда: {' '.join(cmd)}\n  журнал: {log.relative_to(ROOT)}")
    t0 = time.time()
    with open(log, "w", encoding="utf-8") as fh:
        p = subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", errors="replace")
        for line in p.stdout:
            fh.write(line)
            if "findfont" not in line:
                sys.stdout.write("    " + line)
        p.wait()
    if p.returncode:
        raise SystemExit(f"\nШаг {no} завершился ошибкой (код {p.returncode}). Откройте журнал {log.relative_to(ROOT)}; "
                         f"после исправления: python run_dataset_full.py {name} --from {no}")
    say(f"  готово за {(time.time() - t0) / 60:.1f} мин")


def main():
    os.chdir(ROOT)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("name", help="имя выборки латиницей, например s300")
    ap.add_argument("--export", help="экспорт выравнивания MS-DIAL (.txt) — для первого запуска")
    ap.add_argument("--table", help="или готовая таблица (.csv: Sample, Group, признаки)")
    ap.add_argument("--control", help="имя класса контрольной группы (если не распознаётся само)")
    ap.add_argument("--sample-pattern", help="номер пробы из имени файла, например (\\d+)$")
    ap.add_argument("--qc-every", type=int, help="QC после каждых N проб (если в проекте MS-DIAL нет порядка инъекций)")
    ap.add_argument("--batches", help="серии по номерам проб, например 1-40,41-80")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--from", dest="start", type=int, default=1)
    ap.add_argument("--only", default=None)
    ap.add_argument("--skip-long", action="store_true", help="без долгих шагов 5 и 7")
    ap.add_argument("--seeds", type=int, default=19)
    ap.add_argument("--top", type=int, default=12, help="находок на рисунках каждого сравнения")
    ap.add_argument("--n-perm", type=int, default=None, help="перестановок классификации подгрупп (по умолчанию — из настроек)")
    a = ap.parse_args()
    if a.export:
        a.export = str(Path(a.export).resolve())
    if a.table:
        a.table = str(Path(a.table).resolve())
    st = steps(a.name, a)
    if a.list:
        for no, title, cmd, _ in st:
            say(f"{no}. {title}\n   {'(проверка)' if cmd == 'check' else ' '.join(cmd)}")
        return
    sel = [int(x) for x in a.only.split(",")] if a.only else [s[0] for s in st if s[0] >= a.start]
    t0 = time.time()
    state = None
    for no, title, cmd, long in st:
        if no not in sel or (a.skip_long and long):
            continue
        if cmd == "check":
            say(f"\n{'=' * 70}\nШаг 1. {title}")
            state = check(a.name, a)
            continue
        if no == 2:
            if (ROOT / "datasets" / f"{a.name}.json").exists() and state != "prepare":
                say(f"\nШаг 2 пропущен: выборка {a.name} уже подготовлена (datasets/{a.name}.json)")
                continue
            if not (a.export or a.table):
                raise SystemExit("Для подготовки укажите --export или --table")
            run(no, title, cmd, a.name)
            say(f"\nВыборка подготовлена. Теперь заполните metadata/metadata_{a.name}.csv (пол M/F, возраст; include = 0 и "
                f"exclude_reason для исключаемых проб), проверьте datasets/{a.name}.json и запустите:\n"
                f"    python run_dataset_full.py {a.name} --from 3")
            return
        if no == 7 and not (ROOT / "datasets" / f"{a.name}_subgroups.json").exists():
            say(f"\nШаг 7 пропущен: нет datasets/{a.name}_subgroups.json (пример — examples/ПРИМЕР_subgroups.json)")
            continue
        run(no, title, cmd, a.name)
    say(f"\nГотово за {(time.time() - t0) / 60:.0f} мин. Результаты: results_{a.name}/ (report/ — отчёт и рисунки"
        + (", subgroups/ — подгруппы" if (ROOT / "datasets" / f"{a.name}_subgroups.json").exists() else "") + ")")


if __name__ == "__main__":
    main()
