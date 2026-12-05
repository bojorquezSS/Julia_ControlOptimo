"""Audita preservación histórica, trazabilidad y reproducción sin optimizar."""
import csv
import hashlib
import json
from pathlib import Path
import tomllib


# Calcula huellas binarias para incluir también las figuras históricas en la auditoría.
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# Lee manifiestos TOML sin modificar los datos originales.
def toml(path):
    return tomllib.loads(Path(path).read_text(encoding="utf-8"))


audit = Path(__file__).resolve().parent
root = audit.parents[2]
previous = json.loads((audit / "huellas_previas.json").read_text(encoding="utf-8-sig"))
graphic = str(root / "Tr4" / "graficar_control.jl")
changed = []
missing = []
# Revisa cada archivo existente antes de implementar el contador; solo cambia el generador autorizado.
for path, expected in previous.items():
    if not Path(path).is_file():
        missing.append(path)
    elif sha256(path) != expected:
        changed.append(path)
assert not missing, missing
assert changed == [graphic], changed
new_experiments = [str(p) for p in (root / "Tr4" / "experimentos").rglob("*")
                   if p.is_file() and str(p) not in previous]
assert not new_experiments, new_experiments
expected_images = {"estados_epidemiologicos.png", "control_anual.png", "contribuciones_costo.png",
                   "estados_epidemiologicos_contrafactual.png", "contador_vacunacion.png"}
report = {"accepted": True, "preexisting_files_checked": len(previous),
          "unchanged_preexisting_files": len(previous)-1, "authorized_modified_files": changed,
          "missing_files": missing, "new_files_in_experimentos": new_experiments, "experiments": {}}
# Comprueba ambas regeneraciones y cada vínculo entre resultados, código y cinco imágenes.
for experiment in ("E1", "E2"):
    folders = sorted((root / "Tr4" / "resultados").glob(f"contador_{experiment}_*"))
    assert len(folders) >= 2
    folder = folders[-1]
    manifest = toml(folder / "manifiesto_contador.toml")
    validation = toml(folder / "validacion_contador.toml")
    figures_manifest = toml(folder / "manifiesto_figuras.toml")
    assert validation["accepted"] and all(validation["checks"].values())
    assert not manifest["optimizer_used"] and not figures_manifest["optimizer_used"]
    # Verifica que el manifiesto corresponde al código final y a las fuentes originales aceptadas.
    for path, expected in manifest["source_and_code_sha256"].items():
        assert sha256(path) == expected, path
    # Verifica las tablas, validaciones y comprobaciones independientes exportadas.
    for path, expected in manifest["output_sha256"].items():
        assert sha256(path) == expected, path
    figures = Path(manifest["figures_path"])
    assert {p.name for p in figures.iterdir()} == expected_images
    # Comprueba las cinco imágenes contra sus huellas de exportación.
    for name, expected in figures_manifest["images_sha256"].items():
        assert sha256(figures / name) == expected, name
    csv_path = folder / "vacunaciones_anuales.csv"
    identical = csv_path.read_bytes() == (folders[-2] / "vacunaciones_anuales.csv").read_bytes()
    assert identical, "Las dos ejecuciones produjeron CSV diferentes"
    rows = list(csv.DictReader(csv_path.open(encoding="utf-8", newline="")))
    assert len(rows) == (17 if experiment == "E1" else 25)
    report["experiments"][experiment] = {
        "folder": str(folder), "figures": str(figures), "images_count": len(expected_images),
        "csv_identical_between_executions": identical,
        "all_validation_checks_passed": True, "final_code_and_source_hashes_verified": True,
        "normalized_total": validation["normalized_total"], "total_per_100000": validation["total_per_100000"],
        "max_adaptive_quadrature_error": validation["max_adaptive_quadrature_error"],
        "max_vf_balance_error": validation["max_vf_balance_error"],
        "counterfactual_total": validation["counterfactual_total"]}
    print(experiment, folder, figures, sep="\n")
    print("year | annual_per_100000 | cumulative_per_100000")
    # Presenta las cifras al cierre de cada año conservando precisión completa en los CSV.
    for row in rows:
        print(f"{row['year']} | {float(row['annual_per_100000']):.6f} | "
              f"{float(row['cumulative_per_100000']):.6f}")
(audit / "validacion_preservacion.json").write_text(
    json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(json.dumps(report, ensure_ascii=False, indent=2))
