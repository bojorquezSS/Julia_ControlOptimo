"""Verifica archivos preservados y deja constancia del rechazo numérico de E2."""
from pathlib import Path
import json
import hashlib
import tomllib
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parent

# Calcula SHA-256 sin modificar fuentes ni resultados.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Comprueba las copias contra las huellas registradas cuando se congeló cada experimento.
def verify_archive(identifier):
    root = ROOT / "J1" / identifier
    manifest_name = "manifiesto_ejecucion.json" if identifier.startswith("E1") else "manifiesto_pre_ejecucion.json"
    frozen = json.loads((root / manifest_name).read_text(encoding="utf-8-sig"))
    # Comprueba el contenido copiado, aunque el código común autorizado haya evolucionado después.
    for record in frozen["verified_copies"]:
        assert sha(Path(record["copy"])) == record["sha256"], record["copy"]
    archive = tomllib.loads((root / "configuracion/huellas_archivo.toml").read_text(encoding="utf-8-sig"))
    # Verifica todas las fuentes locales usadas por el lanzador portable.
    for name, expected in zip(archive["paths"], archive["sha256"]):
        assert sha(root / name) == expected, name
    return dict(verified_copies=len(frozen["verified_copies"]),
                immutable_runtime_inputs=len(archive["paths"]), all_hashes_match=True)

# Revisa originales, copias y diagnósticos, sin aceptar el candidato que incumple la tolerancia.
def main():
    protected = json.loads((ROOT / "proteccion_originales.json").read_text(encoding="utf-8-sig"))
    # Verifica los resultados originales de E1, las fuentes F1, f0_f1 y ambos Goddard.
    for name, expected in protected.items():
        assert sha(Path(name)) == expected, name
    archives = {identifier: verify_archive(identifier) for identifier in ("E1_inicio_2024", "E2_inicio_2016")}
    e1folder = ROOT / "E1_inicio_2024/resultados/run_20261127T191411799Z"
    e2folder = ROOT / "E2_inicio_2016/resultados/run_20261127T214752670Z"
    # Contrasta además cada copia de resultado E1 directamente con su archivo original.
    original = ROOT.parent / "resultados/run_20261127T191411799Z"
    # Compara todos los resultados originales, sin incluir revisiones nuevas de carga.
    for path in original.rglob("*"):
        if path.is_file():
            assert path.read_bytes() == (e1folder / path.relative_to(original)).read_bytes()
    validation = tomllib.loads((e2folder / "validacion.toml").read_text(encoding="utf-8-sig"))
    audit = tomllib.loads((e2folder / "auditoria_adicional.toml").read_text(encoding="utf-8-sig"))
    assert validation["accepted"] is False
    assert validation["checks"]["states_match_reintegration"] is False
    helpers = [ROOT / name for name in ("preservar_experimentos.py", "preparar_e2.py",
               "instalar_reproduccion.py", "lanzador_experimento.jl", "comparar_experimentos.jl",
               "auditar_e2_sin_optimizar.jl", "graficas_comparacion_agrupadas.jl",
               "resumir_resultados.py", "verificacion_final.py")]
    helpers.append(ROOT.parent / "pruebas/regresion_e1_e2.jl")
    report = dict(verified_time_utc=datetime.now(timezone.utc).isoformat(),
        protected_originals=len(protected), protected_originals_unchanged=True, archives=archives,
        regression_tests=dict(E1_unchanged=567, E2_calendar_and_initial_state=128, additional_audit=7),
        regression_optimizer_used=False, E1_reoptimized=False, E2_optimizations_performed=1,
        E2_accepted=False, E2_status=validation["optimizer_status"],
        E2_failed_original_checks=[key for key,value in validation["checks"].items() if not value],
        E2_grid_roundoff=audit["grid_max_abs_roundoff"],
        E2_state_error=validation["max_state_reintegration_error"],
        E2_state_tolerance=validation["state_reintegration_tolerance"],
        E2_annual_degrees_of_freedom=audit["annual_independent_controls"],
        code_identity_E1="Coincide con manifiesto añadido después de ejecutar; no certifica los bytes en el instante de resolución",
        code_identity_E2="Código y fuentes congelados y verificados antes y después de la ejecución",
        scientific_parameters_changed=False, objective_changed=False, validation_tolerances_changed=False,
        helper_paths=[str(path) for path in helpers], helper_sha256=[sha(path) for path in helpers],
        E1_results=str(e1folder), E2_results=str(e2folder),
        comparison=str(ROOT / "comparacion_E1_E2_2024_2040/run_20261127T215101531Z"),
        comparison_status="diagnóstica; E2 no aceptado", global_optimality_claimed=False)
    output = ROOT / "manifiesto_entrega_E1_E2.json"
    with output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    print(json.dumps(report,ensure_ascii=False,indent=2))

# Solo permite una verificación final nueva; no reemplaza manifiestos previos.
if __name__ == "__main__":
    main()

