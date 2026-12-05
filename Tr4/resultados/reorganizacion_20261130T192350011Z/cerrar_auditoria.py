"""Verifica la preservación y registra los archivos y reportes de la entrega."""
from pathlib import Path
import hashlib
import json
import tomllib

REPORT = Path(__file__).resolve().parent
ROOT = REPORT.parents[2]

# Calcula una huella SHA-256 sin modificar el archivo.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Lee archivos JSON escritos por PowerShell con o sin marca de codificación.
def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

protected = load(REPORT / "protegidos_antes.json")
snapshot = load(REPORT / "instantanea_previa/huellas.json")
errors = []

# Contrasta todos los archivos históricos, las ecuaciones y el entorno bloqueado.
for entry in protected:
    path = Path(entry["ruta"])
    if not path.is_file() or sha(path).lower() != entry["sha256"].lower():
        errors.append(str(path))

# Verifica que la instantánea previa conserva sus bytes originales.
for entry in snapshot:
    path = REPORT / "instantanea_previa" / entry["ruta"]
    if not path.is_file() or sha(path).lower() != entry["sha256"].lower():
        errors.append(str(path))

sources = tomllib.loads((REPORT / "instantanea_previa/Tr4/pruebas/datos_control_f1.toml").read_text(encoding="utf-8-sig"))["provenance"]

# Comprueba también las fuentes originales de Python_HPV registradas antes de reorganizar.
for name, expected in zip(sources["paths"], sources["sha256"]):
    if sha(Path(name)).lower() != expected.lower():
        errors.append(name)

unchanged_reports = []
modified = []

# Identifica cambios activos y demuestra que los reportes de pruebas anteriores permanecen intactos.
for entry in snapshot:
    path = ROOT / entry["ruta"]
    same = sha(path).lower() == entry["sha256"].lower()
    if not same:
        modified.append(str(path))
    if path.suffix in (".csv", ".toml") and "pruebas" in path.parts:
        assert same, f"Se alteró una referencia o reporte anterior: {path}"
        unchanged_reports.append(str(path))

regression_path = REPORT / "regresion_final/regresion_reorganizacion.toml"
regression = tomllib.loads(regression_path.read_text(encoding="utf-8-sig"))
assert regression["passed"] and not regression["optimizer_used"]
entry_reports = []

# Comprueba los informes generados al ejecutar las dos entradas reales del programa.
for experiment in ("E1", "E2"):
    folders = sorted((ROOT / "Tr4/resultados").glob(f"verificacion_{experiment}_*"))
    path = folders[-1] / "validacion_referencia.toml"
    data = tomllib.loads(path.read_text(encoding="utf-8-sig"))
    assert data["accepted"] and not data["optimizer_used"]
    entry_reports.append(str(path))

assert not errors, errors
active = sorted((ROOT / "Tr4").glob("*.jl"))
active += [ROOT / "Tr4/ejecutar_control.ps1", ROOT / "Tr4/pruebas/regresion_reorganizacion.jl",
           ROOT / "Tr4/pruebas/runtests.jl", ROOT / "Tr4/pruebas/validar_solucion_control.jl",
           ROOT / "Tr4/pruebas/ejecutar_pruebas.ps1"]
payload = {
    "passed": True,
    "optimizer_used": False,
    "protected_files_checked": len(protected),
    "snapshot_files_checked": len(snapshot),
    "original_sources_checked": len(sources["paths"]),
    "previous_test_reports_and_fixtures_unchanged": unchanged_reports,
    "protected_files_unchanged": True,
    "snapshot_verified": True,
    "original_sources_unchanged": True,
    "modified_existing_files": modified,
    "active_files": [{"path": str(path), "sha256": sha(path)} for path in active],
    "regression_report": str(regression_path),
    "entry_reports": entry_reports,
    "regression_counts": regression["test_counts"],
    "E1": regression["E1"],
    "E2": regression["E2"],
}
destination = REPORT / "integridad_y_entrega.json"
with destination.open("x", encoding="utf-8") as stream:
    json.dump(payload, stream, ensure_ascii=False, indent=2)
print(f"Integridad verificada: {len(protected)} protegidos, {len(snapshot)} copias y {len(sources['paths'])} fuentes originales.")
print(destination)
