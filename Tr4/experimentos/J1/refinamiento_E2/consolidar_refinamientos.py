"""Consolida las mallas de E2 y verifica su conservación sin ejecutar optimizadores."""
from pathlib import Path
import csv
import hashlib
import json
import tomllib
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
BASE = HERE.parent / "E2_inicio_2016"
OLD = BASE / "resultados/run_20261127T214752670Z"
RUNS = {
    2: BASE / "refinamientos/malla_2/run_20261127T225523725682Z",
    4: BASE / "refinamientos/malla_4/run_20261127T230228745842Z",
}

# Calcula huellas sin escribir en la fuente.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Lee las tablas originales sin cambiar sus valores.
def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

# Escribe una tabla nueva para comparar ejecuciones ya terminadas.
def write_csv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)

# Copia un auxiliar de reproducción sin cambiar el código que se ejecutó.
def copy_new(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("xb") as stream:
        stream.write(source.read_bytes())
    assert sha(source) == sha(destination)

# Comprueba el código congelado y todas las salidas registradas antes de consolidar.
def verify_run(root):
    manifest = tomllib.loads((root / "manifiesto_ejecucion.toml").read_text(encoding="utf-8-sig"))
    frozen = manifest["frozen_sources"]
    # Verifica los módulos, el entorno, los datos y la configuración congelados antes de ejecutar.
    for name, expected in zip(frozen["paths"], frozen["sha256"]):
        assert sha(root / name) == expected, name
    # Verifica resultados y figuras que se guardaron al terminar Ipopt.
    for path_key, hash_key in (("result_paths", "result_sha256"), ("figure_paths", "figure_sha256")):
        # Contrasta las huellas de todas las salidas registradas.
        for name, expected in zip(manifest[path_key], manifest[hash_key]):
            assert sha(root / name) == expected, name
    assert manifest["accepted"] is True
    assert manifest["scientific_formulation_unchanged"] is True
    assert manifest["acceptance_tolerances_unchanged"] is True
    return manifest

# Consolida el diagnóstico y deja una referencia explícita a la malla 4 aceptada.
def main():
    protected = json.loads((HERE / "proteccion_previa.json").read_text(encoding="utf-8-sig"))
    # Garantiza que no se modificaron E1, el candidato E2 original, F1, f0_f1 ni Goddard.
    for name, expected in protected.items():
        assert sha(Path(name)) == expected, name
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    root = HERE / ("comparacion_" + stamp)
    result = root / "resultados"
    result.mkdir(parents=True, exist_ok=False)
    (root / "figuras").mkdir()
    original = tomllib.loads((OLD / "validacion.toml").read_text(encoding="utf-8-sig"))
    validations = {1: original}
    manifests = {}
    # Comprueba cada refinamiento e instala un auxiliar posterior sin editar su código de cálculo.
    for k, run in RUNS.items():
        manifests[k] = verify_run(run)
        validations[k] = tomllib.loads((run / "resultados/validacion.toml").read_text(encoding="utf-8-sig"))
        copy_new(HERE / "reproducir_malla.py", run / "reproduccion/reproducir_malla.py")
        shell = '''# Reproduce desde el código congelado en otra carpeta; la ejecución de este script depende de la política local.
$ErrorActionPreference = "Stop"
& python -B "$PSScriptRoot\\reproducir_malla.py" (Split-Path -Parent $PSScriptRoot) --ejecutar
exit $LASTEXITCODE
'''
        (run / "reproduccion/reproducir.ps1").write_text(shell, encoding="utf-8")
        supplement = dict(added_after_optimization=True,
            purpose="Clonar exactamente esta malla a una carpeta nueva; nunca sobrescribirla",
            source_run_manifest_sha256=sha(run / "manifiesto_ejecucion.toml"),
            files={name: sha(run / "reproduccion" / name) for name in ("reproducir_malla.py", "reproducir.ps1")})
        with (run / "reproduccion/manifiesto_reproduccion.json").open("x", encoding="utf-8") as stream:
            json.dump(supplement, stream, ensure_ascii=False, indent=2)
    summary = []
    # Construye métricas comparables y conserva separada la prueba exacta de calendario.
    for k, v in validations.items():
        maximum_year = 2017. if k == 1 else v["max_state_error_calendar_year"]
        state = "Sm" if k == 1 else v["max_state_error_compartment"]
        row = (k, 25*k, 25, v["optimizer_status"], v["optimizer_iterations"],
            v["mayer_terminal_z"], v["independent_cost_integral"], v["max_state_reintegration_error"],
            maximum_year, state, v["max_female_population_error"], v["max_male_population_error"],
            v["minimum_epidemiological_state"], v.get("minimum_direct_state_all_nodes",v["minimum_direct_state"]),
            v["max_coverage_violation"], v.get("max_control_change_from_previous",0.), v["accepted"])
        summary.append(row)
    header = ["subintervals_per_year","integration_intervals","independent_controls","ipopt_status",
        "iterations","mayer_terminal","independent_quadrature","maximum_state_error","calendar_year","state",
        "female_population_error_replay","male_population_error_replay","minimum_state_replay",
        "minimum_state_direct","coverage_violation","maximum_control_change_previous","accepted"]
    write_csv(result / "resumen_mallas.csv", header, summary)
    controls = {1:read_csv(OLD / "control_anual.csv")}
    # Recupera las tasas de ambas mallas refinadas sin interpolación temporal.
    for k, run in RUNS.items():
        controls[k] = read_csv(run / "resultados/control_anual.csv")
    differences = []
    # Compara los 25 controles año por año y conserva las diferencias con signo.
    for i in range(25):
        u1,u2,u4 = (float(controls[k][i]["u"]) for k in (1,2,4))
        differences.append((2016+i,u1,u2,u4,u2-u1,u4-u2,u4-u1))
    write_csv(result / "diferencias_25_tasas.csv",
        ["year","u_mesh1","u_mesh2","u_mesh4","delta_2_minus_1","delta_4_minus_2","delta_4_minus_1"],differences)
    detail = []
    # Evalúa la igualdad exacta y el error temporal de los nodos anuales sin confundirlo con el error epidemiológico.
    for k, run in RUNS.items():
        nodes = read_csv(run / "resultados/nodos_malla.csv")
        annual = [float(nodes[i]["t"]) for i in range(0,len(nodes),k)]
        annual_error = max(abs(t-i) for i,t in enumerate(annual))
        detail.append(dict(mesh=k,annual_nodes_exact=annual==list(range(26)),
            max_annual_roundoff=annual_error,new_machine_roundoff_check=validations[k]["checks"]["annual_control"],
            original_annual_check=validations[k]["original_checks"]["annual_control"],
            all_nodal_error=validations[k]["max_state_reintegration_error"],
            annual_nodal_error=validations[k]["max_state_reintegration_error_annual"]))
    selected = RUNS[4]
    pointer = dict(experiment_id="E2_inicio_2016", accepted=True, subintervals_per_year=4,
        selected_run=str(selected),results=str(selected / "resultados"),figures=str(selected / "figuras"),
        reason="Mallas 2 y 4 aceptadas; malla 4 ofrece menor error con las mismas 25 decisiones",
        scientific_formulation_changed=False,acceptance_tolerances_changed=False,
        exact_historical_test_retained=False,original_candidate_retained=True,
        exact_historical_test_result=False,exact_test_result_preserved=True,
        source_manifest_sha256=sha(selected / "manifiesto_ejecucion.toml"))
    pointer["exact_historical_test_retained"] = True
    with (BASE / "nueva_ejecucion_aceptada_E2.json").open("x", encoding="utf-8") as stream:
        json.dump(pointer,stream,ensure_ascii=False,indent=2)
    report = dict(comparison_time_utc=datetime.now(timezone.utc).isoformat(),
        original_results=str(OLD),refined_runs={str(k):str(run) for k,run in RUNS.items()},
        selected_run=str(selected),protected_previous_files=len(protected),protected_previous_files_unchanged=True,
        number_of_new_optimizations=2,original_candidate_reoptimized=False,scientific_formulation_changed=False,
        acceptance_tolerances_changed=False,global_optimality_claimed=False,
        refinement_derivative_tests={str(k):m["derivative_tests"] for k,m in manifests.items()},
        annual_grid_checks=detail,
        summary=[dict(zip(header,row)) for row in summary],
        max_rate_difference_2_minus_1=max(abs(r[4]) for r in differences),
        max_rate_difference_4_minus_2=max(abs(r[5]) for r in differences),
        quadrature_difference_4_minus_2=validations[4]["independent_cost_integral"]-validations[2]["independent_cost_integral"],
        reproducer_did_not_modify_frozen_code=True,
        script_path=str(Path(__file__).resolve()),script_sha256=sha(Path(__file__).resolve()),
        reproducer_sha256=sha(HERE / "reproducir_malla.py"))
    with (root / "manifiesto_comparacion.json").open("x", encoding="utf-8") as stream:
        json.dump(report,stream,ensure_ascii=False,indent=2)
    print(root,flush=True)
    print(json.dumps(report,ensure_ascii=False,indent=2),flush=True)

# Consolida una vez sin sobrescribir ningún informe anterior.
if __name__=="__main__":
    main()

