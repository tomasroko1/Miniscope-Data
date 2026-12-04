"""Genera un resumen Markdown de una sesión procesada con Stoixeion."""

import argparse
import csv
from pathlib import Path


def read_table(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sesion", type=Path, required=True)
    parser.add_argument("--senal", required=True, help="Procedencia de S, según la corrida")
    parser.add_argument("--salida", type=Path, required=True)
    args = parser.parse_args()

    phases = read_table(args.sesion / "phase_summary.csv")
    activity_path = args.sesion / "global_factor_phase_activity.csv"
    activity = read_table(activity_path) if activity_path.exists() else []
    keys = {tuple(row[key] for key in ("animal", "day_name", "session"))
            for row in phases + activity}
    if not phases or len(keys) != 1:
        parser.error("Se esperan tablas de una única sesión")
    animal, day, session = keys.pop()
    lines = [f"# {animal} · {day}", "", f"Señal declarada: {args.senal}",
             f"Sesión: `{session}`", f"Fuente: `{args.sesion.resolve()}`", "",
             "## Detección de ensembles", "",
             "| Ajuste | Ensembles detectados | Estado |", "|---|---:|---|"]
    for row in phases:
        status = row["status"].replace("|", "\\|")
        count = row["n_ensembles"] if status == "ok" else "—"
        lines.append(f"| {row['phase']} | {count} | {status} |")

    global_fit = next((row for row in phases if row["phase"] == "GLOBAL_CONCAT"), None)
    if activity and global_fit and global_fit["status"] == "ok":
        lines += ["", "## Grupos del ajuste global por fase", "",
                  "| Ensemble | Fase | Cuadros asignados | Cuadros por minuto |",
                  "|---:|---|---:|---:|"]
        for row in activity:
            rate = float(row["factor_vectors_per_min"])
            lines.append(f"| {row['ensemble']} | {row['phase']} | {row['factor_vectors']} | {rate:.2f} |")
    else:
        lines += ["", "No hay una tabla de actividad por fase para un ajuste global exitoso."]

    args.salida.parent.mkdir(parents=True, exist_ok=True)
    with args.salida.open("x", encoding="utf-8") as file:
        file.write("\n".join(lines) + "\n")
    print(args.salida)


if __name__ == "__main__":
    main()
