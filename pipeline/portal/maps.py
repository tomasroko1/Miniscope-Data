"""Generate the repository's map figure for one registered CaliAli neuron."""

import json
import sys
from pathlib import Path

import numpy as np

import runner

REPO = runner.TEMP.parent
MAP_SIGNALS = {"original", "smin3", "C_raw", "C"}


def run(signal, neuron, directory, update):
    sys.path.insert(0, str(REPO))
    import run_batch
    from core.caliali_loader import read_caliali_traces
    from core.data_loader import load_session

    item, sources = runner.source_paths()
    source = sources["smin3" if signal == "smin3" else "original"]
    field = signal if signal in {"C_raw", "C"} else "S"
    calcium, fps = read_caliali_traces(str(source), signal_name=field)
    tracking_dir = Path(item["database"]).parent.parent
    tracking = load_session(runner.ANIMAL, runner.SESSION, data_dir=str(tracking_dir))
    subsessions = tracking["subsessions"]
    if len(calcium) != 4 or len(subsessions) != 4 or fps != item["fps"]:
        raise ValueError("Las fases o la frecuencia no coinciden con las trazas registradas.")
    inputs = []
    neurons = list(range(item["n_cells"])) if neuron is None else [neuron]
    lengths = []
    for activity, position, expected in zip(calcium, subsessions, item["phases"]):
        x, y = (np.asarray(position[key], dtype=float) for key in ("x", "y"))
        frames = len(activity)
        if activity.shape != (expected["frames"], item["n_cells"]) or len(x) != len(y) or len(x) < 2:
            raise ValueError("Dimensiones de tracking o calcio inesperadas.")
        lengths.append({"phase": expected["source_phase"], "tracking": len(x), "calcium": frames})
        if len(x) != frames:
            old = np.linspace(0, 1, len(x))
            new = np.linspace(0, 1, frames)
            x, y = np.interp(new, old, x), np.interp(new, old, y)
        trace = activity[:, neurons].copy()
        trace[~np.isfinite(activity).all(axis=1)] = np.nan
        inputs.append({"x": x, "y": y, "t": np.arange(frames) / fps, "S": trace})
    provenance = {"source": str(source), "source_sha256": runner.digest(source),
                  "tracking": item["database"], "signal": signal, "neuron_ids": neurons,
                  "frames": lengths, "fps": fps, "code": str(REPO / "run_batch.py"),
                  "code_sha256": runner.digest(REPO / "run_batch.py"),
                  "position_alignment": "Interpolación por longitud cuando difieren los cuadros; sin cotejo de timestamps."}
    (directory / "provenance.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    update("Calculando mapas de actividad")
    caches = run_batch._prepare_rate_maps(inputs, signal_name=field)
    phases = run_batch._phase_names(runner.DAY, len(inputs))
    for column, cell_id in enumerate(neurons):
        filename = "mapa.png" if neuron is not None else f"neuron_{cell_id:04d}.png"
        run_batch._render_cell_figure(runner.ANIMAL, f"Global cell {cell_id:04d}", filename,
                                      [(column, cell_id)] * len(phases), caches, phases, directory)
