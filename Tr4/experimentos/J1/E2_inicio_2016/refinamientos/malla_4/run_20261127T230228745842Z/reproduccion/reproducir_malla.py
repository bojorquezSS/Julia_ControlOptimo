"""Reproduce una malla desde su archivo congelado en una carpeta nueva."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import subprocess
import sys
import tomllib

# Calcula una huella sin modificar el archivo.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Copia contenido exacto y rechaza cualquier intento de sobrescritura.
def copy_exact(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("xb") as stream:
        stream.write(source.read_bytes())
    assert sha(source) == sha(destination)

# Clona el código y las entradas de una ejecución concreta, verificando antes sus huellas.
def reproduce(source, execute=False):
    metadata_path = source / "manifiesto_ejecucion.toml"
    metadata = tomllib.loads(metadata_path.read_text(encoding="utf-8-sig"))
    frozen = metadata["frozen_sources"]
    # Comprueba exactamente el código y la configuración usados por esa ejecución.
    for name, expected in zip(frozen["paths"], frozen["sha256"]):
        assert sha(source / name) == expected, "Cambió una fuente congelada: " + name
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    target = source.parent / (("run_reproduccion_" if execute else "preparacion_reproduccion_") + stamp)
    target.mkdir(exist_ok=False)
    # Conserva las entradas científicas y la versión del algoritmo de esta malla, no las del proyecto actual.
    for sub in ("codigo", "configuracion"):
        # Copia todas las fuentes locales necesarias para remapear las rutas en la nueva ubicación.
        for path in (source / sub).rglob("*"):
            if path.is_file():
                copy_exact(path, target / sub / path.relative_to(source / sub))
    copy_exact(source / "reproducir.ps1", target / "reproducir.ps1")
    copy_exact(Path(__file__).resolve(), target / "reproduccion/reproducir_malla.py")
    (target / "resultados").mkdir()
    (target / "figuras").mkdir()
    provenance = ("source_run = " + json.dumps(str(source), ensure_ascii=False) + "\n"
        + "source_manifest_sha256 = " + json.dumps(sha(metadata_path)) + "\n"
        + "reproducer_sha256 = " + json.dumps(sha(Path(__file__).resolve())) + "\n"
        + "scientific_inputs_changed = false\n")
    (target / "configuracion/origen_reproduccion.toml").write_text(provenance, encoding="utf-8")
    command = ["julia", "--project=" + str(target / "codigo"), "--startup-file=no",
               str(target / "codigo/refinar_e2.jl"), str(target), "--ejecutar"]
    print("Nueva carpeta:", target, flush=True)
    print("Comando:", subprocess.list2cmdline(command), flush=True)
    if execute:
        return subprocess.call(command, cwd=target)
    return 0

# Requiere una ejecución fuente explícita; solo prepara por defecto, sin iniciar otra optimización.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("--ejecutar", action="store_true")
    args = parser.parse_args()
    return reproduce(args.source.resolve(), args.ejecutar)

if __name__ == "__main__":
    sys.exit(main())


