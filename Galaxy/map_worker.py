"""Host-side runner. Only a fixed registered session is accessible to the tool."""

import json
import shutil
import socketserver
import sys
import tempfile
import traceback
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline" / "portal"))
import maps
import runner


class Handler(socketserver.StreamRequestHandler):
    def handle(self):
        self.request.settimeout(120)
        try:
            options = json.loads(self.rfile.readline(1024))
            signal, selection, neuron = (options[key] for key in ("signal", "selection", "neuron"))
            if (signal not in maps.MAP_SIGNALS or selection not in {"one", "all"}
                    or type(neuron) is not int or not 0 <= neuron < 293):
                raise ValueError("Selección de mapas inválida.")
            with tempfile.TemporaryDirectory(prefix="mapas-") as work:
                directory = Path(work)
                maps.run(signal, None if selection == "all" else neuron, directory,
                         lambda stage: print(f"{runner.ANIMAL} {runner.DAY} · {stage}", flush=True))
                figures = sorted(directory.glob("*.png"))
                preview = directory / "mapa.png" if selection == "one" else directory / f"neuron_{neuron:04d}.png"
                if not figures or not preview.is_file():
                    raise RuntimeError("El generador no produjo la imagen esperada.")
                output = directory / "payload.zip"
                with ZipFile(output, "w", compression=ZIP_DEFLATED) as payload:
                    payload.write(preview, "preview.png")
                    payload.write(directory / "provenance.json", "provenance.json")
                    for figure in figures:
                        payload.write(figure, "mapas/" + figure.name)
                self.wfile.write(b"OK\n")
                with output.open("rb") as content:
                    shutil.copyfileobj(content, self.wfile)
        except (BrokenPipeError, ConnectionResetError):
            return
        except Exception:
            traceback.print_exc()
            try:
                self.wfile.write(b"ERROR\nNo se pudieron generar los mapas. Revisar el log del worker.\n")
            except OSError:
                pass


if __name__ == "__main__":
    socket_path = Path(sys.argv[1])
    socket_path.unlink(missing_ok=True)
    with socketserver.UnixStreamServer(str(socket_path), Handler) as server:
        socket_path.chmod(0o600)
        server.serve_forever()
