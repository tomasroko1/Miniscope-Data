"""Expose the versioned Miniscope-Data batch to Galaxy through a local socket."""

import argparse
import hashlib
import json
import os
import re
import shutil
import socket
import socketserver
import subprocess
import sys
import tarfile
import tempfile
import traceback
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCES = {kind: HERE / f"mapas_main_{kind}.json" for kind in ("tracking", "calcium")}
MERGED_SOURCE = HERE / "mapas_main_merged.json"
STATE = "/state/map-batch.sock"
NAS_RESULTS = Path("/mnt/NAS/Tomas/Miniscope-Data/results")
BASE_URL = "https://github.com/tomasroko1/Miniscope-Data"


def metadata():
    tracking, calcium = (json.loads(path.read_text(encoding="utf-8")) for path in SOURCES.values())
    if tracking["commit"] != calcium["commit"]:
        raise ValueError("Las versiones de los cargadores no coinciden.")
    return {"tracking": tracking["tracking"], "calcium": calcium["calcium"],
            "commit": tracking["commit"], "source_code": {key: value["code"]
            for key, value in zip(SOURCES, (tracking, calcium))}}


def options(values):
    signal, animal, session, name = (str(values[key] or "").strip() for key in ("signal", "animal", "session", "run_name"))
    if animal == "all":
        animal = ""
    name = name or "mapas"
    if signal not in {"S", "C_raw", "C"}:
        raise ValueError("Señal inválida.")
    if not re.fullmatch(r"(?:R[0-9]{3})?", animal):
        raise ValueError("Indicá un animal como R005 o dejá el campo vacío.")
    if session and (not animal or not re.fullmatch(r"[0-9]{4}_[0-9]{2}_[0-9]{2}(?:_merged)?\.mat", session)):
        raise ValueError("Para filtrar por sesión indicá el animal y el nombre del .mat.")
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_-]{0,63}", name):
        raise ValueError("El nombre necesita entre 1 y 64 letras, números, guiones o guiones bajos.")
    return signal, animal, session, name


def output_parent(value):
    root = NAS_RESULTS.resolve()
    selected = str(value or "").strip()
    path = Path(selected)
    if ".." in path.parts:
        raise ValueError("La carpeta de salida tiene que estar dentro de results.")
    target = (root / path).resolve()
    try:
        relative = target.relative_to(root)
    except ValueError as error:
        raise ValueError("La carpeta de salida tiene que estar dentro de results.") from error
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_. -]{0,95}", part)
           for part in relative.parts):
        raise ValueError("Revisá el nombre de la carpeta de salida.")
    return target


def execute(request):
    signal, animal, session, name = options(request)
    merged = request.get("merged_input") is True
    if merged:
        source = json.loads(MERGED_SOURCE.read_text(encoding="utf-8"))
        if signal not in {"C", "S"} or (animal and animal not in source["animals"]):
            raise ValueError("Los merged registrados admiten C y S de R004, R005 y R006.")
        batch = HERE.parent / "run_caliali_batch.sh"
        data = Path(source["data_dir"])
        names = [animal] if animal else source["animals"]
        source["input_files"] = [str(path) for name in names
                                 for path in sorted((data / name).glob("*_merged.mat"))
                                 if not session or path.name == session]
        source["code_sha256"] = {
            file: hashlib.sha256((batch.parent / file).read_bytes()).hexdigest()
            for file in ("run_caliali_batch.sh", "run_batch.py", "core/data_loader.py",
                         "core/place_fields.py")
        }
    else:
        source = metadata()
        state_home = Path(os.environ.get("MINISCOPE_GALAXY_HOME",
                                         Path.home() / ".local/share/miniscope-galaxy"))
        batch = state_home / "pipeline/galaxy/main_snapshots" / source["commit"] / "run_caliali_batch.sh"
        data = Path(source["tracking"])
        source.update(code_url=f"{BASE_URL}/blob/{source['commit']}/run_batch.py",
                      shell_script=f"{BASE_URL}/blob/{source['commit']}/run_caliali_batch.sh")
    if animal and not (data / animal).is_dir():
        raise ValueError("El animal no está en DataBase.")
    if session and not (data / animal / session).is_file():
        raise ValueError("La sesión indicada no está en DataBase.")
    if merged and not source["input_files"]:
        raise ValueError("No se encontró un archivo merged para esos filtros.")
    parent = output_parent(request.get("output_folder"))
    parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    destination = Path(tempfile.mkdtemp(prefix=f"{stamp}_{name}_", dir=parent))
    figures_dir = destination / "figuras"
    command = ["bash", str(batch), sys.executable,
               "--signal", signal, "--run-name", name, "--out-dir", str(figures_dir)]
    if merged:
        command.extend(["--data-dir", str(data)])
    if animal:
        command.extend(["--animal", animal])
    if session:
        command.extend(["--session", session])
    print(f"Ejecutando batch main para {animal or 'todos'} {session}: {destination}", flush=True)
    log = destination / "batch.log"
    with log.open("wb") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, timeout=14400, check=True,
                       env=dict(os.environ, MPLBACKEND="Agg", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1"))
    images = sorted(figures_dir.rglob("*.png"))
    if not images:
        raise ValueError(f"El batch no generó imágenes. Consultá {log}.")
    manifest = destination / "provenance.json"
    manifest.write_text(json.dumps({
        **source,
        "command": command, "output_parent": str(parent), "output_dir": str(figures_dir), "images_count": len(images),
        "images": [str(path.relative_to(figures_dir)) for path in images],
    }, indent=2), encoding="utf-8")
    return figures_dir, images


class Handler(socketserver.StreamRequestHandler):
    def handle(self):
        self.request.settimeout(60)
        try:
            directory, images = execute(json.loads(self.rfile.readline(2048)))
            self.wfile.write((json.dumps({"output_dir": str(directory), "count": len(images)}) + "\n").encode())
            with tarfile.open(fileobj=self.wfile, mode="w|") as stream:
                for path in images:
                    stream.add(path, arcname=str(path.relative_to(directory)), recursive=False)
        except (BrokenPipeError, ConnectionResetError):
            return
        except Exception as error:
            traceback.print_exc()
            try:
                message = str(error) if isinstance(error, ValueError) else "Falló el batch. Revisá el log del worker."
                self.wfile.write((json.dumps({"error": message}) + "\n").encode())
            except OSError:
                pass


def receive_maps(response, destination):
    result = json.loads(response.readline(8192))
    if "error" in result:
        raise ValueError(result["error"])
    count = 0
    destination.mkdir()
    with tarfile.open(fileobj=response, mode="r|") as stream:
        for entry in stream:
            source = Path(entry.name)
            if not entry.isfile() or source.suffix != ".png" or source.is_absolute() or ".." in source.parts:
                raise ValueError("El batch devolvió una entrada que no es un mapa PNG válido.")
            name = "__".join(source.parts)
            with stream.extractfile(entry) as content, (destination / name).open("xb") as target:
                shutil.copyfileobj(content, target)
            count += 1
    if count == 0 or count != result["count"]:
        raise ValueError("La colección recibida no coincide con la cantidad de mapas del batch.")
    print(f"{count} mapas PNG. Carpeta en el NAS: {result['output_dir']}")


def client(config, destination):
    with open(config, encoding="utf-8") as stream:
        request = json.load(stream)
    options(request)
    request["output_folder"] = str(request.get("output_folder") or "").strip()
    merged = "tracking" not in request and "calcium" not in request
    request["merged_input"] = merged
    inputs = {"merged": MERGED_SOURCE} if merged else SOURCES
    for kind, registered_path in inputs.items():
        source_path = request.pop(kind, None)
        if merged and not source_path:
            continue
        candidate = Path(source_path).read_text(encoding="utf-8")
        if json.loads(candidate) != json.loads(registered_path.read_text(encoding="utf-8")):
            raise ValueError("El registro de fuentes no corresponde a la revisión instalada.")
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as connection:
        connection.settimeout(15000)
        connection.connect(STATE)
        connection.sendall(json.dumps(request).encode() + b"\n")
        with connection.makefile("rb") as response:
            receive_maps(response, destination)


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="mode", required=True)
    worker = commands.add_parser("worker")
    worker.add_argument("socket", type=Path)
    generate = commands.add_parser("client")
    generate.add_argument("config", type=Path)
    generate.add_argument("destination", type=Path)
    args = parser.parse_args()
    if args.mode == "client":
        client(args.config, args.destination)
        return
    args.socket.unlink(missing_ok=True)
    with socketserver.UnixStreamServer(os.fspath(args.socket), Handler) as server:
        args.socket.chmod(0o600)
        server.serve_forever()


if __name__ == "__main__":
    main()
