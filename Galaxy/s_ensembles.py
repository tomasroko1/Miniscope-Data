"""Galaxy client and cluster worker for deconvolution and Stoixeion."""
import argparse
import base64
import csv
import json
import os
import re
import socket
import socketserver
import subprocess
import sys
from pathlib import Path
from uuid import uuid4

ROOT = Path("/mnt/NAS/Tomas/Miniscope-Data")
REF = ROOT / "temp/ensembles_caliali_revision_20261113_b"
REDECONV = ROOT / "temp/redeconvolucion_caliali_codigo_20261113"
RUNS = ROOT / "results/galaxy_deconvolucion"
MATLAB = "/usr/local/MATLAB/R2017a/bin/matlab"
CALIALI = "/mnt/NAS/MATLAB/common_functions/CaliAli-main"
ANIMALS = {"R004", "R005", "R006"}
MODELS = {"ar1", "ar2"}
HERE = Path(__file__).resolve().parent


def sessions():
    rows = json.loads((REF / "manifest.json").read_text())["sessions"]
    return {row["animal"]: row for row in rows if row["animal"] in ANIMALS
            and row["status"] == "ready" and row["day_name"].startswith("T1_")}


def matlab(expression, directory, log):
    with (directory / log).open("wb") as stream:
        subprocess.run([MATLAB, "-nodisplay", "-nosplash", "-nodesktop", "-singleCompThread", "-r",
                        f"try, {expression}; exit(0); catch ME, disp(getReport(ME,'extended')); exit(1); end;"],
                       stdout=stream, stderr=subprocess.STDOUT, cwd=directory, timeout=14400, check=True)


def literal(value):
    return "'" + str(value).replace("'", "''") + "'"


def read_signal(path, field):
    import h5py
    import numpy as np
    with h5py.File(path, "r") as data:
        return [np.asarray(data[ref]) for ref in np.asarray(data["traces"][field]).ravel()]


def deconvolve(animal, model, smin):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    selected = sessions().get(animal)
    if not selected or model not in MODELS or type(smin) not in (int, float) or not -10 <= smin <= -1:
        raise ValueError("Elegí un animal y un modelo registrados, con smin entre −10 y −1.")
    run = RUNS / uuid4().hex
    run.mkdir(parents=True)
    source = Path(selected["source"])
    initial = source.with_name(source.name.replace("CaliAli_traces_", "CaliAli_result_"))
    original_code = (REDECONV / "redeconvolucion.m").read_text(encoding="utf-8")
    assert original_code.count("'foopsi', 'ar2', smin") == 1
    code = original_code.replace("'foopsi', 'ar2', smin", f"'foopsi', '{model}', smin")
    code = code.replace("'model','ar2'", f"'model','{model}'")
    (run / "redeconvolucion.m").write_text(code, encoding="utf-8")
    target = run / "traces.mat"
    args = ",".join([literal(initial), literal(source), literal(target), str(smin), literal(CALIALI)])
    matlab(f"addpath({literal(run)}); redeconvolucion({args})", run, "deconvolucion.log")
    raw, old, new = (read_signal(path, key) for path, key in
                     ((source, "C_raw"), (source, "S"), (target, "S")))
    assert len(raw) == len(old) == len(new) == 4
    assert all(a.shape == b.shape == c.shape for a, b, c in zip(raw, old, new))
    assert all(np.array_equal(np.isnan(a), np.isnan(b)) for a, b in zip(raw, new))
    phase = 1
    frame, cell = np.unravel_index(np.nanargmax(raw[phase]), raw[phase].shape)
    fps = selected["fps"]
    window = slice(max(0, frame - int(5 * fps)), min(len(raw[phase]), frame + int(5 * fps)))
    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(10, 5), layout="constrained")
    for axis, trace, label in zip(axes, (raw, old, new), ("C_raw", "S original", f"FOOPSI {model.upper()}")):
        offset = np.arange(len(trace[phase]))[window] / fps
        axis.plot(offset, trace[phase][window, cell])
        axis.set_ylabel(label)
    axes[-1].set_xlabel("Tiempo en Sample (s)")
    fig.suptitle(f"{animal} · {selected['day_name']} · neurona CaliAli {cell}")
    fig.savefig(run / "trazas.png", dpi=140)
    plt.close(fig)
    reference = {"id": run.name, "animal": animal, "session": selected["session"],
                 "day": selected["day_name"], "model": model, "smin": smin,
                 "source": str(source), "vectors": str(target),
                 "positive_fraction": [float((phase[np.isfinite(phase)] > 0).mean()) for phase in new]}
    (run / "referencia.json").write_text(json.dumps(reference, indent=2), encoding="utf-8")
    return {"reference": run / "referencia.json", "preview": run / "trazas.png"}


def ensembles(reference):
    import numpy as np
    from scipy.io import savemat

    run_id = reference.get("id", "")
    if not re.fullmatch(r"[0-9a-f]{32}", run_id):
        raise ValueError("Referencia de S inválida.")
    run = RUNS / run_id
    if json.loads((run / "referencia.json").read_text()) != reference:
        raise ValueError("La referencia no coincide con una salida del workflow.")
    selected = sessions()[reference["animal"]]
    signals = read_signal(run / "traces.mat", "S")
    original = read_signal(Path(selected["source"]), "S")
    if len(signals) != 4 or len(original) != 4:
        raise ValueError("Se esperaban cuatro fases en la sesión registrada.")
    n_cells = original[0].shape[1]
    if n_cells < 30 or any(
        phase.shape != source.shape or source.shape[1] != n_cells
        or not np.array_equal(np.isnan(phase), np.isnan(source))
        for phase, source in zip(signals, original)
    ):
        raise ValueError("La S generada no coincide con las dimensiones o la máscara de la S original.")
    s, t = np.empty((1, 4), object), np.empty((1, 4), object)
    for i, phase in enumerate(signals):
        s[0, i], t[0, i] = phase, np.arange(len(phase)) / selected["fps"]
    output = run / f"stoixeion-{uuid4().hex}"
    destination = output / "inputs" / reference["animal"] / reference["session"]
    destination.parent.mkdir(parents=True)
    mapping = np.tile(np.arange(1, n_cells + 1)[:, None], (1, 4))
    savemat(destination, {"act": {"S": s, "t": t, "mapping": mapping},
                          "sess": {"day_name": selected["day_name"]}}, do_compression=True)
    tables = output / "tables"
    sid = f"{reference['animal']}_{destination.stem}"
    args = ",".join(map(literal, (sid, output / "inputs", REF / "Stoixeion", tables)))
    matlab(f"addpath({literal(REF / 'code')}); rng(20261105,'twister'); run_stoixeion_fast({args},false)",
           output, "stoixeion.log")
    summary = tables / "phase_summary.csv"
    with summary.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        raise ValueError("Stoixeion no produjo un resumen.")
    return {"summary": summary}


class Handler(socketserver.StreamRequestHandler):
    def handle(self):
        try:
            request = json.loads(self.rfile.readline(16384))
            files = (deconvolve(request["animal"], request["model"], request["smin"])
                     if request["mode"] == "deconvolve" else ensembles(request["reference"]))
            result = {key: base64.b64encode(path.read_bytes()).decode() for key, path in files.items()}
        except Exception as error:
            print(repr(error), file=sys.stderr, flush=True)
            result = {"error": str(error)}
        self.wfile.write(json.dumps(result).encode() + b"\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("worker", "deconvolve", "ensembles"))
    parser.add_argument("files", nargs="+", type=Path)
    args = parser.parse_args()
    if args.mode == "worker":
        path, = args.files
        path.unlink(missing_ok=True)
        with socketserver.UnixStreamServer(str(path), Handler) as worker:
            path.chmod(0o600)
            worker.serve_forever()
        return
    config, *outputs = args.files
    request = json.loads(config.read_text(encoding="utf-8"))
    request["mode"] = args.mode
    if args.mode == "ensembles":
        request["reference"] = json.loads(Path(request["reference"]).read_text(encoding="utf-8"))
    with socket.socket(socket.AF_UNIX) as channel:
        channel.settimeout(15000)
        channel.connect("/state/s-ensembles.sock")
        channel.sendall(json.dumps(request).encode() + b"\n")
        with channel.makefile("rb") as stream:
            result = json.loads(stream.readline(8000000))
    if "error" in result:
        raise ValueError(result["error"])
    for path, key in zip(outputs, ("reference", "preview") if args.mode == "deconvolve" else ("summary",)):
        path.write_bytes(base64.b64decode(result[key]))


if __name__ == "__main__":
    main()
