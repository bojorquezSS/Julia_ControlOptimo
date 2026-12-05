"""Conserva cada refinamiento por copias verificadas antes de optimizarlo."""
from pathlib import Path
from datetime import datetime, timezone
import argparse
import hashlib
import json
import tomllib
import shutil

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "E2_inicio_2016"
EXPERIMENTS = Path(__file__).resolve().parent / '../..'

# Calcula una huella de contenido sin modificar la fuente.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Copia un archivo a una ruta nueva y comprueba su identidad.
def copy_exact(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("xb") as stream:
        stream.write(source.read_bytes())
    assert sha(source) == sha(destination)

# Congela una malla con la misma configuración científica y los controles anteriores como semilla.
def prepare(k, previous):
    assert k in (1, 2, 4)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    root = BASE / "refinamientos" / ("malla_" + str(k)) / ("run_" + stamp)
    root.mkdir(parents=True, exist_ok=False)
    # Conserva todos los módulos, pruebas y referencias del archivo E2 ya verificado.
    for sub in ("codigo", "configuracion"):
        # Recorre la carpeta completa sin transformar el contenido de sus archivos.
        for source in (BASE / sub).rglob("*"):
            if source.is_file():
                copy_exact(source, root / sub / source.relative_to(BASE / sub))
    copy_exact(BASE / "reproducir.ps1", root / "reproducir.ps1")
    copy_exact(HERE / "refinar_e2.jl", root / "codigo/refinar_e2.jl")
    # Preserva las tasas de la ejecución previa; no las fija como restricciones.
    for name in ("control_anual.csv", "validacion.toml"):
        copy_exact(previous / name, root / "configuracion/inicializacion" / name)
    settings = ("subintervals_per_year = " + str(k) + "\n"
        + "previous_results = " + json.dumps(str(previous), ensure_ascii=False) + "\n"
        + "previous_controls_sha256 = " + json.dumps(sha(previous / "control_anual.csv")) + "\n"
        + "solver = \"Ipopt\"\nmethod = \"gauss_legendre_3\"\nindependent_controls = 25\n"
        + "state_acceptance_tolerance = 1e-7\n"
        + "initialization = \"tasas previas reintegradas; no se inicializan multiplicadores\"\n")
    (root / "configuracion/refinamiento.toml").write_text(settings, encoding="utf-8")
    (root / "resultados").mkdir()
    (root / "figuras").mkdir()
    shell = '''# Reproduce esta malla en una carpeta nueva mediante el preparador común; no sobrescribe resultados.
$ErrorActionPreference = "Stop"
Write-Output "Consulte el comando Julia y el preparador registrados en el manifiesto de esta ejecución."
'''
    (root / "reproducir_refinamiento.ps1").write_text(shell, encoding="utf-8")
    print(root, flush=True)
    return root

# Registra originales y copias antiguas que este estudio no está autorizado a modificar.
def protect():
    target = HERE / "proteccion_previa.json"
    if target.exists():
        raise RuntimeError("La protección previa ya existe")
    old = json.loads((EXPERIMENTS / "proteccion_originales.json").read_text(encoding="utf-8"))
    # Añade todos los archivos preexistentes de E1 y E2, antes de crear refinamientos.
    for directory in (EXPERIMENTS / "J1" / "E1_inicio_2024", BASE):
        # Recorre resultados, figuras, código y configuración de los dos experimentos originales.
        for path in directory.rglob("*"):
            if path.is_file() and "refinamientos" not in path.parts:
                old[str(path)] = sha(path)
    with target.open("x", encoding="utf-8") as stream:
        json.dump(old, stream, ensure_ascii=False, indent=2)
    print("Archivos preexistentes protegidos:", len(old), flush=True)

# Verifica que el estudio no haya modificado ningún archivo previo protegido.
def verify():
    old = json.loads((HERE / "proteccion_previa.json").read_text(encoding="utf-8"))
    # Contrasta las huellas de todos los archivos preexistentes protegidos.
    for name, expected in old.items():
        assert sha(Path(name)) == expected, name
    print("Archivos preexistentes intactos:", len(old), flush=True)

# Expone preparación y verificación sin iniciar optimizaciones de manera implícita.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("proteger", "preparar", "verificar"))
    parser.add_argument("--malla", type=int)
    parser.add_argument("--anterior", type=Path)
    args = parser.parse_args()
    if args.operation == "proteger":
        protect()
    elif args.operation == "verificar":
        verify()
    else:
        if args.malla is None or args.anterior is None:
            parser.error("Indicar --malla y --anterior")
        prepare(args.malla, args.anterior.resolve())

if __name__ == "__main__":
    main()

