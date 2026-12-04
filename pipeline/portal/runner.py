"""Run Stoixeion on one session using the registered CaliAli traces."""

import csv
import hashlib
import json
import os
import subprocess
from pathlib import Path

import h5py
import matplotlib
import numpy as np
from scipy.io import savemat

matplotlib.use("Agg")
import matplotlib.pyplot as plt

TEMP = Path("/mnt/NAS/Tomas/Miniscope-Data/temp")
REFERENCE = TEMP / "ensembles_caliali_revision_20261113_b"
MATLAB = Path("/usr/local/MATLAB/R2017a/bin/matlab")
ANIMAL = "R005"
SESSION = "2026_06_19_merged.mat"
DAY = "T1_SD_VEH"
PHASES = ("OF1", "SAMPLE", "TEST", "OF2")
SIGNALS = {"original": "S original de CaliAli", "smin3": "S recalculada · smin −3"}


def source_paths():
    reference = json.loads((REFERENCE / "manifest.json").read_text())
    item = next(row for row in reference["sessions"] if row["animal"] == ANIMAL and row["session"] == SESSION)
    original = Path(item["source"])
    alternative = TEMP / "redeconv_smin3_sesiones_20261113" / ANIMAL / DAY / "CaliAli_results" / original.name
    return item, {"original": original, "smin3": alternative}


def read_traces(path):
    with h5py.File(path) as document:
        def read_cells(key):
            return [
                np.empty(0) if document[ref].attrs.get("MATLAB_empty", 0) else np.array(document[ref])
                for ref in np.array(document["traces"][key]).ravel()
            ]

        signals = read_cells("S")
        frames = [value.ravel() for value in read_cells("raw_frame")]
        phases = ["".join(map(chr, value.ravel().astype(int))) for value in read_cells("session")]
        fps = float(np.array(document["fps"]).item())
    return signals, frames, phases, fps


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def prepare(signal, directory):
    item, paths = source_paths()
    source = paths[signal]
    signals, frames, phases, fps = read_traces(source)
    expected = [phase["source_phase"] for phase in item["phases"]]
    counts = [phase["frames"] for phase in item["phases"]]
    n_cells = item["n_cells"]
    if phases != expected or len(signals) != 4 or len(frames) != 4 or fps != item["fps"]:
        raise ValueError("Las fases o la frecuencia no coinciden con el registro de CaliAli.")
    if signal != "original":
        original, reference_frames, _, _ = read_traces(paths["original"])
        for current, old, times, old_times in zip(signals, original, frames, reference_frames):
            if not np.array_equal(times, old_times) or not np.array_equal(np.isnan(current), np.isnan(old)):
                raise ValueError("La versión recalculada tiene cuadros o máscaras distintos.")
    matrices = np.empty((1, 4), dtype=object)
    timestamps = np.empty((1, 4), dtype=object)
    for index, (activity, frame, count) in enumerate(zip(signals, frames, counts)):
        if activity.shape != (count, n_cells) or not np.array_equal(frame, np.arange(count)):
            raise ValueError("Dimensiones o numeración de cuadros inesperadas.")
        if np.isinf(activity).any() or (activity < 0).any():
            raise ValueError("S contiene valores fuera del rango esperado.")
        matrices[0, index] = activity
        timestamps[0, index] = frame / fps
    target = directory / "inputs" / ANIMAL / SESSION
    target.parent.mkdir(parents=True)
    savemat(target, {
        "act": {"S": matrices, "t": timestamps, "mapping": np.tile(np.arange(1, n_cells + 1)[:, None], (1, 4))},
        "sess": {"day_name": DAY},
    }, do_compression=True)
    return {"signal": signal, "source": str(source), "source_sha256": digest(source),
            "phases": dict(zip(PHASES, counts)), "fps": fps, "n_cells": n_cells}


def plot_outputs(outputs, directory):
    activity = outputs / "global_factor_phase_activity.csv"
    if not activity.is_file():
        return
    with activity.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    factors = sorted({int(row["ensemble"]) for row in rows})
    if not factors:
        return
    values = {(int(row["ensemble"]), row["phase"]): float(row["factor_vectors_per_min"]) for row in rows}
    figure, axes = plt.subplots(figsize=(8.4, 3.8), layout="constrained")
    positions = np.arange(4)
    width = 0.8 / len(factors)
    for index, factor in enumerate(factors):
        axes.bar(positions - 0.4 + (index + 0.5) * width,
                 [values.get((factor, phase), np.nan) for phase in PHASES], width,
                 label=f"Ensamble {factor}")
    axes.set(xticks=positions, xticklabels=["OF1", "Sample", "Test", "OF2"],
             ylabel="Cuadros asignados por minuto", title="Ensambles globales por fase")
    axes.spines[["top", "right"]].set_visible(False)
    axes.legend(frameon=False, ncol=min(len(factors), 4))
    figure.savefig(directory / "ensambles.png", dpi=155)
    plt.close(figure)


def summarize(outputs, directory):
    with (outputs / "phase_summary.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = set(PHASES) | {"GLOBAL_CONCAT"}
    found = [row["phase"] for row in rows]
    if len(found) != len(set(found)) or not set(found) <= expected:
        raise ValueError("La tabla de Stoixeion tiene fases duplicadas o inesperadas.")
    summary = []
    for phase in (*PHASES, "GLOBAL_CONCAT"):
        row = next((record for record in rows if record["phase"] == phase), None)
        ok = row is not None and row["status"] == "ok"
        summary.append({"phase": phase, "count": int(float(row["n_ensembles"])) if ok else None,
                        "status": row["status"] if row else "Sin salida de Stoixeion"})
    plot_outputs(outputs, directory)
    return summary


def run(signal, directory, update):
    provenance = prepare(signal, directory)
    code = REFERENCE / "code" / "run_stoixeion_fast.m"
    stoixeion = REFERENCE / "Stoixeion"
    outputs = directory / "tables"
    provenance.update(animal=ANIMAL, session=SESSION, code=str(code), code_sha256=digest(code),
                      stoixeion_sha256=digest(stoixeion / "Stoixeion.m"),
                      portal_runner_sha256=digest(Path(__file__)), seed=20261105)
    (directory / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    sid = f"{ANIMAL}_{Path(SESSION).stem}"
    args = [sid, directory / "inputs", stoixeion, outputs]
    literals = ",".join("'" + str(arg).replace("'", "''") + "'" for arg in args)
    code_dir = str(code.parent).replace("'", "''")
    expression = (f"try, addpath('{code_dir}'); rng(20261105,'twister'); "
                  f"run_stoixeion_fast({literals},false); exit(0); "
                  "catch ME, disp(getReport(ME,'extended')); exit(1); end;")
    update("Ejecutando Stoixeion en MATLAB")
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    with (directory / "matlab.log").open("wb") as log:
        subprocess.run([str(MATLAB), "-nodisplay", "-nodesktop", "-nosplash", "-singleCompThread",
                        "-r", expression], cwd=directory, stdout=log, stderr=subprocess.STDOUT,
                       env=env, timeout=7200, check=True)
    update("Generando la figura")
    return summarize(outputs, directory)
