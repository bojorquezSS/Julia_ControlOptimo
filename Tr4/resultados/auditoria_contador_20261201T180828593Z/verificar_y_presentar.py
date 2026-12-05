"""Verifica preservación, manifiestos y tablas; prepara el reporte numérico de la auditoría."""
import csv
import hashlib
import json
from pathlib import Path
import tomllib


# Calcula huellas binarias de datos, código y figuras sin modificar sus fuentes.
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# Recupera manifiestos escritos por la auditoría Julia con precisión numérica completa.
def read_toml(path):
    return tomllib.loads(Path(path).read_text(encoding="utf-8"))


# Lee las filas originales sin redondear los valores utilizados en las comprobaciones.
def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


audit = Path(__file__).resolve().parent
root = audit.parents[2]
previous = json.loads((audit / "huellas_previas.json").read_text(encoding="utf-8-sig"))
changed = [path for path, expected in previous.items()
           if not Path(path).is_file() or sha256(path) != expected]
assert not changed, changed
new_protected = [str(p) for name in ("figuras", "experimentos")
                 for p in (root / "Tr4" / name).rglob("*")
                 if p.is_file() and str(p) not in previous]
assert not new_protected, new_protected
report = {"accepted": True, "preexisting_files_checked": len(previous),
          "all_preexisting_files_unchanged": True, "new_figures_or_experiment_files": new_protected,
          "baseline_sha256": sha256(audit / "huellas_previas.json"),
          "verification_code_sha256": sha256(__file__), "experiments": {}}
lines = ["Auditoría numérica Tr4: contador e incidencias acumuladas",
         "Sin nuevas optimizaciones ni figuras; todos los archivos previos permanecen intactos."]
# Contrasta las fuentes y los productos de cada experimento con sus manifiestos nuevos.
for name in ("E1_inicio_2024", "E2_inicio_2016"):
    folder = audit / name
    metadata = read_toml(folder / "manifiesto_auditoria.toml")
    validation = read_toml(folder / "validacion_auditoria.toml")
    assert validation["accepted"] and all(validation["checks"].values())
    assert not metadata["optimizer_used"] and not metadata["new_figures_generated"]
    # Verifica tanto la cadena de procedencia como todas las tablas exportadas.
    for field in ("source_sha256", "output_sha256"):
        for path, expected in metadata[field].items():
            assert sha256(path) == expected, path
    assert (folder / "vacunaciones_anuales.csv").read_bytes() == Path(metadata["counter_source_csv"]).read_bytes()
    report["experiments"][metadata["experiment"]] = {
        "all_checks_passed": True, "checks_count": len(validation["checks"]),
        "sources_and_outputs_sha256_verified": True,
        "counter_csv_identical_to_figure_source": True,
        "normalized_total": validation["stored_normalized_total"],
        "total_per_100000": validation["stored_total_per_100000"],
        "max_independent_integral_error": validation["max_independent_integral_error"]}
    lines.extend(["", name, "year | coverage_percent | u_per_year | annual_normalized | annual_per_100000 | cumulative_per_100000"])
    # Redondea únicamente la presentación; las tablas y validaciones conservan los valores originales.
    for row in read_csv(folder / "vacunaciones_anuales.csv"):
        lines.append(f"{row['year']} | {float(row['coverage_nominal_percent']):.6f} | "
                     f"{float(row['effective_rate_per_year']):.9f} | {float(row['annual_normalized']):.10f} | "
                     f"{float(row['annual_per_100000']):.6f} | {float(row['cumulative_per_100000']):.6f}")
    lines.extend(["", "flow | sex | optimal_per_100000 | counterfactual_per_100000 | avoided_per_100000"])
    # Presenta diferencias por sexo, sin sumar denominadores poblacionales distintos.
    for row in read_csv(folder / "comparacion_flujos.csv"):
        lines.append(f"{row['flow']} | {row['sex_reference']} | {float(row['optimal_per_100000']):.9f} | "
                     f"{float(row['counterfactual_per_100000']):.9f} | {float(row['avoided_per_100000']):.9f}")
    lines.extend(["", "Razones normalizadas con referencia femenina común del modelo:"])
    # Mantiene explícita la limitación de los denominadores absolutos no documentados.
    for row in read_csv(folder / "indicadores_derivados.csv"):
        lines.append(json.dumps(row, ensure_ascii=False))
    lines.append(json.dumps(validation, ensure_ascii=False))
comparison = read_toml(audit / "comparacion_2024_2040" / "manifiesto_comparacion.toml")
# Verifica los datos que sustentan la comparación del horizonte común.
for field in ("source_sha256", "output_sha256"):
    for path, expected in comparison[field].items():
        assert sha256(path) == expected, path
assert comparison["different_initial_epidemiological_states_2024"]
lines.extend(["", "Comparación 2024–2040", json.dumps(comparison, ensure_ascii=False)])
lines.extend(["", "Estados al inicio de 2024", (audit / "comparacion_2024_2040" / "estados_inicio_2024.csv").read_text(encoding="utf-8")])
lines.extend(["", "Limitaciones: eventos de transición; no personas únicas ni diagnósticos clínicamente confirmados.",
              "Las razones femeninas son cocientes del modelo con normalización común; la correspondencia absoluta requiere N_f de referencia.",
              "La incidencia masculina tiene su propia referencia; no se suma directamente con la femenina.",
              "No se interpreta ningún cociente como eficacia clínica ni costo económico."])
text = "\n".join(lines) + "\n"
(audit / "informe_auditoria.txt").write_text(text, encoding="utf-8")
report["report_sha256"] = sha256(audit / "informe_auditoria.txt")
(audit / "validacion_preservacion.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
print(text)
print(json.dumps(report, ensure_ascii=False, indent=2))
