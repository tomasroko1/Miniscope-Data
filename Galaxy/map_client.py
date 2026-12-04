"""Bridge from a Galaxy job to the isolated maps worker on its own server."""

import argparse
import json
import shutil
import socket
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--signal", required=True, choices=("original", "smin3", "C_raw", "C"))
    parser.add_argument("--selection", required=True, choices=("one", "all"))
    parser.add_argument("--neuron", required=True, type=int)
    parser.add_argument("--preview", required=True, type=Path)
    parser.add_argument("--bundle", required=True, type=Path)
    parser.add_argument("--provenance", required=True, type=Path)
    parser.add_argument("--worker", default="/state/map-worker.sock")
    args = parser.parse_args()
    source = json.loads(args.source.read_text(encoding="utf-8"))
    registered = json.loads(Path(__file__).with_name("fuente_r005_t1.json").read_text(encoding="utf-8"))
    if source != registered:
        raise ValueError("La fuente tiene que ser la sesión registrada por la herramienta Fuentes de mapas.")
    request = {"signal": args.signal, "selection": args.selection, "neuron": args.neuron}
    with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as connection:
        connection.settimeout(3600)
        connection.connect(args.worker)
        connection.sendall(json.dumps(request).encode() + b"\n")
        with connection.makefile("rb") as response:
            if response.readline(64) != b"OK\n":
                raise RuntimeError(response.readline(512).decode().strip() or "No respondió el generador de mapas.")
            payload = Path("mapa-job.zip")
            with payload.open("wb") as stream:
                shutil.copyfileobj(response, stream)
    with ZipFile(payload) as result:
        args.preview.write_bytes(result.read("preview.png"))
        args.provenance.write_bytes(result.read("provenance.json"))
        with ZipFile(args.bundle, "w", compression=ZIP_DEFLATED) as bundle:
            for name in result.namelist():
                if name.startswith("mapas/") or name == "provenance.json":
                    bundle.writestr(name, result.read(name))
    payload.unlink()


if __name__ == "__main__":
    main()
