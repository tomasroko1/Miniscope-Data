"""Adapta las dos etapas de Stoixeion a los archivos gestionados por Galaxy."""

import argparse
import csv
from io import StringIO
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.error import HTTPError
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from resumir_ensembles import read_table


def execute(step, fases, actividad, senal=""):
    with TemporaryDirectory(prefix="miniscope-galaxy-") as folder:
        directory = Path(folder)
        phases = directory / "phase_summary.csv"
        activity = directory / "global_factor_phase_activity.csv"
        phases.write_text(fases, encoding="utf-8")
        activity.write_text(actividad, encoding="utf-8")

        if step == "preparar":
            identity = ("animal", "day_name", "session")
            phase_fields = set(csv.DictReader(StringIO(fases)).fieldnames or ())
            activity_fields = set(csv.DictReader(StringIO(actividad)).fieldnames or ())
            if not {*identity, "phase", "n_ensembles", "status"} <= phase_fields:
                raise ValueError("En «Detección por fase», elegí phase_summary.csv.")
            if not {*identity, "ensemble", "phase", "factor_vectors", "factor_vectors_per_min"} <= activity_fields:
                raise ValueError("En «Actividad de grupos», elegí global_factor_phase_activity.csv.")
            phase_rows = read_table(phases)
            activity_rows = read_table(activity)
            keys = {tuple(row[field] for field in identity) for row in phase_rows + activity_rows}
            if not phase_rows or len(keys) != 1:
                raise ValueError("Las tablas deben corresponder a una única sesión.")
            return [fases, actividad]

        if not senal.strip():
            raise ValueError("Indicá la procedencia de la señal.")
        summary = directory / "resumen.md"
        subprocess.run(
            [sys.executable, str(Path(__file__).resolve().parent.parent / "resumir_ensembles.py"),
             "--sesion", str(directory), "--senal", senal.strip(), "--salida", str(summary)],
            stdout=subprocess.DEVNULL, check=True,
        )
        return [summary.read_text(encoding="utf-8")]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paso", choices=("preparar", "resumir"))
    parser.add_argument("--modo-worker", action="store_true")
    parser.add_argument("--entradas", type=Path)
    parser.add_argument("--salidas", type=Path, nargs="+")
    args = parser.parse_args()

    if args.modo_worker:
        try:
            json.dump(execute(args.paso, **json.load(sys.stdin)), sys.stdout, ensure_ascii=True)
        except ValueError as error:
            parser.exit(2, f"Error de entradas: {error}\n")
        return

    count = 2 if args.paso == "preparar" else 1
    if not args.entradas or not args.salidas or len(args.salidas) != count:
        parser.error(f"El paso {args.paso} requiere un archivo de entradas y {count} salida(s).")

    inputs = json.loads(args.entradas.read_text(encoding="utf-8"))
    payload = {
        "fases": Path(inputs["fases"]).read_text(encoding="utf-8-sig"),
        "actividad": Path(inputs["actividad"]).read_text(encoding="utf-8-sig"),
        "senal": inputs.get("senal", ""),
    }
    relay = os.environ.get("MINISCOPE_RELAY_URL")
    if relay:
        request = Request(
            f"{relay.rstrip('/')}/{args.paso}",
            data=json.dumps(payload).encode("utf-8"),
            headers={"Authorization": f"Bearer {os.environ['MINISCOPE_RELAY_TOKEN']}",
                     "Content-Type": "application/json"},
        )
        try:
            with urlopen(request, timeout=120) as response:
                outputs = json.load(response)
        except HTTPError as error:
            if error.code == 422:
                message = error.read().decode("utf-8", errors="replace").strip()
                if message.startswith("Error de entradas:"):
                    parser.exit(2, f"{message}\n")
            parser.exit(1, f"Galaxy no pudo completar el paso en ek-srv-01 (HTTP {error.code}).\n")
    else:
        try:
            outputs = execute(args.paso, **payload)
        except ValueError as error:
            parser.exit(2, f"Error de entradas: {error}\n")

    for destination, content in zip(args.salidas, outputs, strict=True):
        destination.write_text(content, encoding="utf-8")


if __name__ == "__main__":
    main()
