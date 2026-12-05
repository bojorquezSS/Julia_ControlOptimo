"""Extrapola tablas validadas a una referencia femenina fija; no ejecuta el modelo."""
import ast
import csv
from datetime import datetime, timezone
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import re
import sys
import tomllib

sys.dont_write_bytecode = True
TR4 = Path(__file__).resolve().parent
ROOT = TR4.parent
PYTHON_ROOT = ROOT.parent / "Python_HPV"
MATLAB_ROOT = ROOT.parent / "Matlab"
AUDIT = TR4 / "resultados" / "auditoria_contador_20261201T180828593Z"
FEMALE = ("Sf", "Vf", "If", "L", "H", "Cf")


# Calcula una huella binaria sin modificar el archivo consultado.
def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# Lee manifiestos existentes sin cargar módulos científicos ni ejecutar sus funciones.
def read_toml(path):
    return tomllib.loads(Path(path).read_text(encoding="utf-8"))


# Recupera los textos numéricos completos de un CSV para evitar redondeos intermedios.
def read_csv(path):
    with Path(path).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


# Escribe exclusivamente archivos nuevos y conserva los decimales completos calculados.
def write_csv(path, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Guarda metadatos nuevos; los decimales se representan como cadenas de precisión completa.
def write_json(path, data):
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2, default=str)
        stream.write("\n")


# Extrae las entradas demográficas literales sin importar ni alterar el módulo original.
def demographic_counts(path):
    tree = ast.parse(Path(path).read_text(encoding="utf-8-sig"))
    # Localiza únicamente el diccionario de datos originales, sin evaluar código científico.
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == "_INPUT_COUNTS" for t in node.targets):
            return ast.literal_eval(node.value), node.lineno
    raise ValueError("No se encontró _INPUT_COUNTS en " + str(path))


# Recupera la serie MATLAB original eliminando comentarios, sin ejecutar MATLAB.
def matlab_population(path):
    text = Path(path).read_text(encoding="utf-8-sig")
    match = re.search(r"pob\.Nf_datos\s*=\s*\[(.*?)\];", text, re.S)
    if match is None:
        raise ValueError("No se encontró pob.Nf_datos")
    numbers = re.sub(r"%[^\n]*", "", match.group(1))
    return tuple(int(x) for x in re.findall(r"\d+", numbers))


# Contrasta mapas históricos de procedencia antes de utilizar los resultados auditados.
def verify_hashes(mapping):
    # Revisa cada ruta preservada y rechaza cualquier fuente modificada.
    for path, expected in mapping.items():
        if sha256(path) != expected:
            raise ValueError("Cambió una fuente validada: " + path)


# Captura código, resultados y figuras anteriores para comprobar su conservación al terminar.
def protected_snapshot():
    folders = (TR4, ROOT / "ejemplos", PYTHON_ROOT / "src", PYTHON_ROOT / "tests" / "fixtures" / "demography",
               PYTHON_ROOT / "results" / "Tr4" / "calibracion" / "F1" / "run_20261113_181039")
    paths = {p.resolve() for folder in folders for p in folder.rglob("*") if p.is_file()}
    paths.update((ROOT / "Project.toml", ROOT / "Manifest.toml"))
    paths.update((MATLAB_ROOT / "9 - Parametrización Revisada" / name)
                 for name in ("main_BD_ParamRev2016_2040.m", "BD_Rev_2016a2040.mat", "BD_Rev_A2.mat"))
    return {str(p): sha256(p) for p in sorted(paths)}


# Verifica el dato CONAPO en Python, las copias aceptadas, MATLAB y la configuración F1.
def reference_population(output):
    from scipy.io import loadmat

    source = PYTHON_ROOT / "src" / "hpv" / "parameters" / "demography.py"
    counts, line = demographic_counts(source)
    series = tuple(counts["Nf_datos"])
    assert len(series) == 25 and all(type(x) is int and x > 0 for x in series)
    n_ref = series[0]  # Primer elemento del calendario explícito 2016–2040; personas, no miles.
    versions = []
    copies = [source] + sorted((TR4 / "experimentos").rglob("demography.py"))
    # Compara todas las copias de parámetros que contienen las entradas demográficas originales.
    for path in copies:
        if "_INPUT_COUNTS" not in path.read_text(encoding="utf-8-sig"):
            continue
        other, _ = demographic_counts(path)
        assert tuple(other["Nf_datos"]) == series, str(path)
        versions.append(dict(path=str(path), source_type="python_parameter_table", N_ref_f=n_ref,
                             entire_2016_2040_series_identical=True, sha256=sha256(path),
                             same_bytes_as_preserved_fixture="not_applicable_python_copy"))
    fixtures = PYTHON_ROOT / "tests" / "fixtures" / "demography"
    fixture_manifest = json.loads((fixtures / "manifest.json").read_text(encoding="utf-8"))
    # Verifica los bytes preservados y su correspondencia con los archivos MATLAB disponibles.
    for name, record in fixture_manifest["files"].items():
        assert sha256(fixtures / name) == record["sha256"]
        current = Path(record["workspace_source"])
        if name.endswith(".m.txt"):
            assert matlab_population(fixtures / name) == series
            assert matlab_population(current) == series
        versions.append(dict(path=str(current), source_type="matlab_source_or_saved_output", N_ref_f=n_ref,
                             entire_2016_2040_series_identical="checked_in_m_source" if name.endswith(".m.txt") else "see_mat_checks",
                             sha256=sha256(current), same_bytes_as_preserved_fixture=sha256(current) == record["sha256"]))
    mat = loadmat(fixtures / "BD_Rev_2016a2040.mat", simplify_cells=True)
    assert float(mat["pf"]["N0F"]) == 1.0
    if "pob" in mat and "Nf_datos" in mat["pob"]:
        assert tuple(map(int, mat["pob"]["Nf_datos"])) == series
    config_path = PYTHON_ROOT / "results" / "Tr4" / "calibracion" / "F1" / "run_20261113_181039" / "configuracion.json"
    f1 = json.loads(config_path.read_text(encoding="utf-8"))
    scientific_path = Path(f1["source"])
    scientific = json.loads(scientific_path.read_text(encoding="utf-8"))
    observation_denominators = scientific["inputs"]["observations"]["denominators"]
    assert f1["demography_mode"] == scientific["demography_mode"] == "constant_population_differentiated"
    assert abs(sum(f1["initial_state"][state] for state in FEMALE) - 1) <= 1e-9
    write_csv(output / "versiones_fuentes.csv", versions)
    # Conserva la discrepancia de denominadores observacionales; nunca los sustituye por CONAPO.
    denominator_rows = [dict(year=2016+i, conapo_Nf_15_49=series[i],
                             f1_observation_denominator=Decimal(str(value)),
                             difference=Decimal(series[i])-Decimal(str(value)),
                             fixed_scaling_N_ref_f=n_ref) for i, value in enumerate(observation_denominators)]
    write_csv(output / "denominadores_conapo_y_f1.csv", denominator_rows)
    metadata = dict(N_ref_f=n_ref, country="México", sex="female", age_min_inclusive=15, age_max_inclusive=49,
                    reference_year=2016, units="women; absolute persons", fixed_for_all_years_and_experiments=True,
                    source_path=str(source), dictionary="_INPUT_COUNTS", field="Nf_datos", index_zero_based=0,
                    dictionary_line=line, authority_as_documented="CONAPO; referencias internas R443 y R444",
                    source_matlab=str(MATLAB_ROOT / "9 - Parametrización Revisada" / "main_BD_ParamRev2016_2040.m"),
                    local_source_version="SBS 10/09/2026; migración Python 21/10/2026–27/10/2026",
                    official_conapo_release="No identificada explícitamente en los metadatos locales; no se sustituye por otra edición",
                    all_python_population_series_identical=True, matlab_population_series_identical=True,
                    female_model_reference=1, vaccination_target_population_2016=counts["P15_19_f"][0],
                    reference_is_not_vaccination_target=True, calibration_configuration=str(config_path),
                    scientific_configuration=str(scientific_path), f1_observation_denominators=observation_denominators,
                    f1_observation_denominators_differ_from_conapo=True,
                    observation_denominator_source="original_data.sicam.Pob_F; selected scientific_configuration inputs.observations",
                    compatibility="Compatible como elección de escala para compartimentos femeninos normalizados a uno; no demuestra una correspondencia absoluta de la calibración",
                    calibration_caveat="F1 convierte incidencias a conteos con sus denominadores observacionales anuales; estos son diferentes de Nf_datos CONAPO y permanecen intactos")
    write_json(output / "poblacion_referencia.json", metadata)
    return Decimal(n_ref), metadata


# Convierte las tablas existentes de un experimento sin reintegrar ni modificar sus trayectorias.
def scale_experiment(name, n_ref, output):
    source = AUDIT / name
    folder = output / name
    folder.mkdir()
    metadata = read_toml(source / "manifiesto_auditoria.toml")
    validation = read_toml(source / "validacion_auditoria.toml")
    verify_hashes(metadata["source_sha256"])
    verify_hashes(metadata["output_sha256"])
    assert validation["accepted"] and all(validation["checks"].values())
    reference = Path(metadata["optimal_reference"])
    saved_config = read_toml(reference / "configuracion.toml")
    expected_years = list(range(metadata["initial_year"], metadata["terminal_year"]))
    controls = read_csv(reference / "control_anual.csv")
    original = read_csv(source / "vacunaciones_anuales.csv")
    assert [int(r["year"]) for r in original] == expected_years
    counter_tol = validation["counter_tolerances_unchanged"]
    parameters = read_toml(source / "parametros_y_metodo.toml")
    population_tol = Decimal(str(parameters["profile"]["numerical"]["population_tolerance"]))
    assert len(controls) == len(original) == len(expected_years)
    rows = []
    running = Decimal(0)
    max_cumulative_difference = Decimal(0)
    # Multiplica solo las cantidades normalizadas; conserva tasas, coberturas y escalas por 100,000 originales.
    for row, control in zip(original, controls):
        assert Decimal(row["effective_rate_per_year"]) == Decimal(control["u"])
        assert abs(Decimal(row["coverage_nominal_percent"])-100*Decimal(control["coverage_nominal"])) <= Decimal(str(counter_tol["coverage_atol"]))
        scaled = dict(row)
        annual, cumulative = Decimal(row["annual_normalized"]), Decimal(row["cumulative_normalized"])
        scaled["annual_mx_equivalent"] = n_ref*annual
        scaled["cumulative_mx_equivalent"] = n_ref*cumulative
        scaled["N_ref_f"] = int(n_ref)
        assert scaled["annual_mx_equivalent"]/n_ref == annual
        assert scaled["cumulative_mx_equivalent"]/n_ref == cumulative
        running += annual
        difference = abs(running-cumulative)
        max_cumulative_difference = max(max_cumulative_difference, difference)
        assert difference <= Decimal(str(counter_tol["counter_atol"])) + Decimal(str(counter_tol["counter_rtol"]))*abs(cumulative)
        assert abs(Decimal(row["annual_per_100000"])/100000-annual) <= Decimal(str(counter_tol["conversion_atol"]))
        assert abs(Decimal(row["cumulative_per_100000"])/100000-cumulative) <= Decimal(str(counter_tol["conversion_atol"]))
        rows.append(scaled)
    write_csv(folder / "vacunaciones_mexico.csv", rows)
    flow_rows = []
    flow_sums = {}
    # Escala únicamente los flujos femeninos auditados para ambos escenarios y conserva sus acumulados.
    for row in read_csv(source / "flujos_anuales.csv"):
        if row["sex_reference"] != "female":
            continue
        converted = dict(row, annual_mx_equivalent=n_ref*Decimal(row["annual_normalized"]),
                         cumulative_mx_equivalent=n_ref*Decimal(row["cumulative_normalized"]), N_ref_f=int(n_ref))
        assert converted["annual_mx_equivalent"]/n_ref == Decimal(row["annual_normalized"])
        assert converted["cumulative_mx_equivalent"]/n_ref == Decimal(row["cumulative_normalized"])
        key = (row["scenario"], row["flow"])
        flow_sums[key] = flow_sums.get(key, Decimal(0)) + Decimal(row["annual_normalized"])
        assert abs(flow_sums[key]-Decimal(row["cumulative_normalized"])) <= Decimal(str(counter_tol["counter_atol"]))
        flow_rows.append(converted)
    write_csv(folder / "flujos_femeninos_mexico.csv", flow_rows)
    avoided = []
    # Mantiene separados los eventos femeninos evitados y excluye completamente la incidencia masculina.
    for row in read_csv(source / "comparacion_flujos.csv"):
        if row["sex_reference"] != "female" or row["flow"] == "vacunacion":
            continue
        converted = dict(experiment=metadata["experiment"], initial_year=expected_years[0], last_year=expected_years[-1], **row)
        # Aplica la misma referencia a óptimo, contrafactual y diferencia sin redondear.
        for prefix in ("optimal", "counterfactual", "avoided"):
            converted[prefix+"_mx_equivalent"] = n_ref*Decimal(row[prefix+"_normalized"])
        arithmetic_difference = Decimal(row["counterfactual_normalized"])-Decimal(row["optimal_normalized"])
        assert abs(arithmetic_difference-Decimal(row["avoided_normalized"])) <= Decimal(str(counter_tol["counter_atol"]))
        converted["N_ref_f"] = int(n_ref)
        avoided.append(converted)
    cf_meta = read_toml(metadata["counterfactual_manifest"])
    state_rows = []
    # Convierte exclusivamente los seis compartimentos femeninos de las dos trayectorias ya guardadas.
    for scenario, path in (("optimal", reference / "trayectoria_controlada.csv"),
                           ("no_new_vaccination", Path(metadata["counterfactual_manifest"]).parent / "trayectoria_sin_vacunacion.csv")):
        # Conserva cada instante y cada estado normalizado original junto a su equivalente poblacional.
        for row in read_csv(path):
            converted = dict(scenario=scenario, t=row["t"], year=row["year"])
            normalized_total = sum((Decimal(row[state]) for state in FEMALE), Decimal(0))
            assert abs(normalized_total-1) <= population_tol
            # No incluye estados masculinos ni el acumulador de costo en esta conversión.
            for state in FEMALE:
                converted[state+"_normalized"] = row[state]
                converted[state+"_mx_equivalent"] = n_ref*Decimal(row[state])
                assert converted[state+"_mx_equivalent"]/n_ref == Decimal(row[state])
            state_rows.append(converted)
    assert all(value == 0 for value in cf_meta["annual_rates"])
    assert saved_config["state_initial"] == cf_meta["initial_state"]
    write_csv(folder / "estados_femeninos_mexico.csv", state_rows)
    total = dict(experiment=metadata["experiment"], initial_year=expected_years[0], last_year=expected_years[-1],
                 N_ref_f=int(n_ref), cumulative_normalized=original[-1]["cumulative_normalized"],
                 cumulative_per_100000=original[-1]["cumulative_per_100000"],
                 cumulative_mx_equivalent=rows[-1]["cumulative_mx_equivalent"],
                 sum_annual_mx_equivalent=n_ref*running,
                 sum_vs_cumulative_mx_equivalent=n_ref*(running-Decimal(original[-1]["cumulative_normalized"])))
    checks = dict(accepted_sources_verified=True, original_rates_and_coverages_preserved=True,
                  exact_decimal_conversion_and_inverse=True, population_reference_fixed=True,
                  annual_sum_matches_cumulative_with_original_tolerance=True,
                  max_cumulative_difference_normalized=max_cumulative_difference,
                  max_cumulative_difference_mx=n_ref*max_cumulative_difference,
                  female_states_preserved_and_scaled=True, male_results_not_scaled=True,
                  counterfactual_initial_state_identical=True, original_counter_tolerances=counter_tol)
    write_json(folder / "validacion_conversion.json", checks)
    write_json(folder / "manifiesto_conversion.json", dict(experiment=metadata["experiment"], N_ref_f=int(n_ref),
               audit_source=str(source / "manifiesto_auditoria.toml"), optimal_reference=str(reference),
               counterfactual_manifest=metadata["counterfactual_manifest"],
               source_sha256={str(p): sha256(p) for p in source.iterdir() if p.is_file()},
               conversion="MX_equivalent=N_ref_f*normalized; no additional w_y", trajectories_reintegrated=False,
               optimizer_called=False, figures_generated=False, output_sha256={str(p): sha256(p) for p in folder.iterdir() if p.is_file()}))
    return total, avoided, rows


# Ejecuta solo conversiones de escala sobre los resultados aceptados y verifica la preservación completa.
def main():
    with localcontext() as context:
        context.prec = 60  # Suficiente para multiplicar y sumar exactamente los decimales originales de los CSV.
        before = protected_snapshot()
        output = TR4 / "resultados" / "poblacion_referencia" / ("run_"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ"))
        output.mkdir(parents=True, exist_ok=False)
        write_json(output / "huellas_previas.json", before)
        n_ref, population = reference_population(output)
        totals, avoided_all, display = [], [], []
        # Aplica una única referencia de 2016 a ambos experimentos, sin interpolar población ni trayectorias.
        for name in ("E1_inicio_2024", "E2_inicio_2016"):
            total, avoided, annual_rows = scale_experiment(name, n_ref, output)
            totals.append(total)
            avoided_all.extend(avoided)
            display.append((name, annual_rows))
        write_csv(output / "totales_vacunacion_mexico.csv", totals)
        write_csv(output / "eventos_femeninos_evitados_mexico.csv", avoided_all)
        changed = [path for path, expected in before.items() if not Path(path).is_file() or sha256(path) != expected]
        assert not changed, changed
        new_protected = [str(p) for name in ("figuras", "experimentos") for p in (TR4 / name).rglob("*")
                         if p.is_file() and str(p.resolve()) not in before]
        assert not new_protected, new_protected
        validation = dict(accepted=True, preexisting_files_checked=len(before), all_preexisting_files_unchanged=True,
                          new_figure_or_experiment_files=new_protected, population_source_verified=True,
                          decimal_precision=60, numerical_integration_performed=False, optimization_performed=False,
                          male_scaling_status="Pendiente N_ref_m independiente; N_ref_f nunca se utiliza para hombres",
                          f1_observation_denominator_difference_documented=True)
        write_json(output / "validacion_poblacion_referencia.json", validation)
        interpretation = ["Referencia fija: mujeres de 15–49 años de México en 2016; N_ref_f="+str(n_ref),
                          "Extrapolación de cantidades normalizadas a esa escala; no proyección demográfica de 2016–2040.",
                          "Entradas a Vf: eventos modelados; no necesariamente personas únicas ni dosis administradas.",
                          "El modelo no distingue edades de Sf; la cobertura nominal ya incorpora la ponderación de 15–19 años.",
                          "No se vuelven a multiplicar w_y; tasas; coberturas ni pesos del costo.",
                          "Los denominadores observacionales de F1 son distintos; esta escala no reproduce sus conteos históricos.",
                          "Los resultados masculinos requieren N_ref_m independiente."]
        lines = interpretation + ["", "Totales de vacunación:", json.dumps(totals, ensure_ascii=False, default=str)]
        # Redondea únicamente las tablas de presentación, manteniendo intactos los CSV calculados.
        for name, rows in display:
            lines.extend(["", name, "year | annual_mx_equivalent_rounded | cumulative_mx_equivalent_rounded"])
            # Muestra enteros aproximados de eventos, no un nuevo redondeo de los datos utilizados para validar.
            for row in rows:
                lines.append(f"{row['year']} | {row['annual_mx_equivalent']:,.0f} | {row['cumulative_mx_equivalent']:,.0f}")
        lines.extend(["", "Eventos femeninos evitados:", json.dumps(avoided_all, ensure_ascii=False, indent=2, default=str)])
        with (output / "informe_poblacion_referencia.txt").open("x", encoding="utf-8") as stream:
            stream.write("\n".join(lines)+"\n")
        inputs = {p: before[p] for p in before if "demography" in p or "main_BD" in p or "scientific_configuration.json" in p}
        manifest = dict(N_ref_f=int(n_ref), population_reference=population, interpretation=interpretation,
                        arithmetic="Decimal; 60 significant digits; source CSV decimal strings; no rounding in CSV outputs",
                        code_path=str(Path(__file__).resolve()), code_sha256=sha256(__file__),
                        calibration_configuration_sha256=sha256(population["calibration_configuration"]),
                        source_demography_sha256=inputs, full_preservation_snapshot=str(output / "huellas_previas.json"),
                        original_audit=str(AUDIT), accepted_experiments=["E1 original 2024–2040", "E2 malla 4 2016–2040"],
                        numerical_integration_performed=False, optimization_performed=False, figures_generated=False,
                        existing_code_files_modified=[], code_files_created=[str(Path(__file__).resolve())],
                        output_sha256={str(p): sha256(p) for p in output.rglob("*") if p.is_file()})
        write_json(output / "manifiesto_poblacion_referencia.json", manifest)
        print("\n".join(lines))
        print(json.dumps(validation, ensure_ascii=False, indent=2))
        print("OUTPUT:", output)


# Genera siempre una carpeta nueva y no ofrece opciones para optimizar, recalibrar o reintegrar.
if __name__ == "__main__":
    main()
