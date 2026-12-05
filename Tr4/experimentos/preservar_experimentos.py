"""Conserva experimentos y fuentes por copia verificada; nunca elimina ni sobrescribe originales."""
from pathlib import Path
import csv
import hashlib
import json
import tomllib
from datetime import datetime, timezone
import argparse

TR4 = Path(__file__).resolve().parents[1]
JULIA = TR4.parent
PYTHON = JULIA.parent / "Python_HPV"
ORIGINAL = TR4 / "resultados/run_20261127T191411799Z"
FIGURES = TR4 / "figuras/run_20261127T191411799Z"
EXPERIMENTS = TR4 / "experimentos"

# Calcula una huella sin modificar el archivo.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Escribe un archivo nuevo o verifica que una copia preexistente sea idéntica.
def exact_copy(source, destination):
    payload = source.read_bytes()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists():
        if destination.read_bytes() != payload:
            raise RuntimeError("Se rechaza sobrescribir una copia distinta: " + str(destination))
    else:
        with destination.open("xb") as stream:
            stream.write(payload)
    assert sha(source) == sha(destination)
    return dict(source=str(source), copy=str(destination), sha256=sha(source))

# Serializa manifiestos nuevos sin reemplazar resultados ya conservados.
def write_new_json(path, payload):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, ensure_ascii=False, indent=2)
        stream.write("\n")

# Recupera versiones exactas del entorno bloqueado por Manifest.toml.
def versions():
    manifest = tomllib.loads((JULIA / "Manifest.toml").read_text(encoding="utf-8"))
    names = ("OptimalControl","CTDirect","CTModels","CTParser","ADNLPModels",
             "NLPModelsIpopt","Ipopt","Ipopt_jll","OrdinaryDiffEq","ForwardDiff","Plots")
    return dict(julia=manifest["julia_version"],
                packages={name:manifest["deps"][name][0]["version"] for name in names})

# Copia los archivos locales; distingue los cinco verificados de los scripts auxiliares.
def freeze_code(destination, expected=None):
    copied = []
    files = [p for p in TR4.iterdir() if p.is_file() and p.suffix in (".jl",".ps1",".py")]
    # Conserva también las dependencias de configuración separadas.
    files += [p for p in (TR4 / "configuracion_control").rglob("*") if p.is_file()]
    files += [p for p in (TR4 / "pruebas").rglob("*")
              if p.is_file() and p.suffix in (".jl",".py",".ps1")]
    # Conserva todos los módulos y scripts locales, además del entorno de dependencias.
    for source in files:
        if expected and str(source) in expected and sha(source) != expected[str(source)]:
            raise RuntimeError("El código E1 ya no coincide con el manifiesto: " + str(source))
        copied.append(exact_copy(source, destination / source.relative_to(TR4)))
    # Conserva el entorno de Julia por contenido, sin resolver ni actualizar dependencias.
    for name in ("Project.toml","Manifest.toml"):
        copied.append(exact_copy(JULIA / name, destination / name))
    copied.append(exact_copy(TR4 / "pruebas/datos_control_f1.toml",
                             destination / "pruebas/datos_control_f1.toml"))
    return copied

# Conserva las referencias externas para que el lanzador no dependa de futuras ediciones del proyecto.
def freeze_inputs(destination, snapshot):
    copied, mapping = [], {}
    # Replica las rutas relativas originales para mantener identificable la calibración autorizada.
    for source_name, expected in zip(snapshot["provenance"]["paths"],snapshot["provenance"]["sha256"]):
        source = Path(source_name)
        if sha(source) != expected:
            raise RuntimeError("Cambió una fuente científica: " + source_name)
        if source.is_relative_to(PYTHON):
            relative = Path("referencias/Python_HPV") / source.relative_to(PYTHON)
        elif source.is_relative_to(JULIA):
            relative = Path("referencias/Julia_ControlOptimo") / source.relative_to(JULIA)
        else:
            raise RuntimeError("Fuente sin regla explícita de conservación: " + source_name)
        copied.append(exact_copy(source,destination / relative))
        mapping[source_name] = relative.as_posix()
    return copied,mapping

# Define únicamente los perfiles autorizados, con las opciones numéricas ya utilizadas en E1.
def profile(identifier, snapshot):
    first = 2024 if identifier == "E1_inicio_2024" else 2016
    source = Path(snapshot["source_configuration"])
    calibration = json.loads(source.read_text(encoding="utf-8-sig"))
    names = ("Sf","Vf","If","L","H","Cf","Sm","Im")
    state = snapshot["state_2024"] if first == 2024 else [calibration["initial_state"][k] for k in names]
    return dict(experiment_id=identifier, start_year=first, terminal_year=2041,
        t0=first-2016, tf=25, annual_controls=2041-first, state_initial=state, z_initial=0.,
        initial_state_source=str(source) if first == 2016 else snapshot["source_history"],
        initial_state_field="initial_state" if first == 2016 else "last row, t=8",
        calibration=str(source), parameters=calibration["parameters"],
        conditioning=calibration["conditioning"], frozen=snapshot["frozen"],
        source_initial_state_2016=calibration["initial_state"],
        weights=dict(A_If=10.,A_Im=10.,B=6.,A_L=3.,A_H=3.,A_C=1.),
        weights_status="exploratorios; no calibrados ni definitivos",
        c_max=.99,T_v=1.,demography_mode="constant_population_differentiated",
        epidemiology_history="bloques F1 originales hasta 2023",
        epidemiology_future="constante: último bloque F1 desde 2024",
        history_status="contrafactual controlado 2016–2023" if first == 2016 else "histórico F1 sin modificaciones",
        numerical=dict(disc_method="gauss_legendre_3",ad_backend="manual",ipopt_tol=1e-10,
            ipopt_max_iter=1000,ipopt_bound_relax_factor=0.,initial_control_fraction=.25,
            independent_rtol=1e-11,independent_atol=1e-13,samples_per_year=200,
            state_tolerance=1e-7,nonnegative_tolerance=1e-10,population_tolerance=1e-9,
            absolute_cost_tolerance=1e-7,relative_cost_tolerance=1e-6))

# Conserva E1 antes de cualquier generalización del código común.
def preserve_e1():
    destination = EXPERIMENTS / "J1" / "E1_inicio_2024"
    if (destination / "manifiesto_ejecucion.json").exists():
        raise RuntimeError("E1 ya está conservado; no se sobrescribe")
    saved = tomllib.loads((ORIGINAL / "manifiesto_fuentes.toml").read_text(encoding="utf-8"))
    expected = dict(zip(saved["code_paths"],saved["code_sha256"]))
    snapshot = tomllib.loads((ORIGINAL / "datos_control_f1.toml").read_text(encoding="utf-8"))
    assert sha(TR4 / "pruebas/datos_control_f1.toml") == saved["input_snapshot_sha256"]
    # Crea la estructura obligatoria sin mover ni eliminar ningún original.
    for name in ("codigo","configuracion","resultados","figuras"):
        (destination / name).mkdir(parents=True,exist_ok=True)
    copies = freeze_code(destination / "codigo",expected)
    # Copia cada resultado y figura, conservando su nombre y contenido exactos.
    for original, target in ((ORIGINAL,destination/"resultados"/ORIGINAL.name),
                             (FIGURES,destination/"figuras"/FIGURES.name)):
        # Recorre los archivos existentes; no transforma datos ni imágenes.
        for source in original.rglob("*"):
            if source.is_file():
                copies.append(exact_copy(source,target/source.relative_to(original)))
    copies.append(exact_copy(ORIGINAL/"datos_control_f1.toml",
                             destination/"configuracion/datos_control_f1_original.toml"))
    inputs,mapping = freeze_inputs(destination/"configuracion",snapshot)
    copies += inputs
    write_new_json(destination/"configuracion/rutas_fuentes.json",mapping)
    details = profile("E1_inicio_2024",snapshot)
    write_new_json(destination/"configuracion/perfil.json",details)
    manifest = dict(experiment_id="E1_inicio_2024",original_run_id=ORIGINAL.name,
        execution_time_utc="2026-11-27T19:14:11.799Z",
        preservation_time_utc=datetime.now(timezone.utc).isoformat(),
        original_results=str(ORIGINAL),original_figures=str(FIGURES),
        profile=details,environment=versions(),verified_copies=copies,
        code_identity="Cinco archivos coinciden exactamente con el manifiesto guardado de E1",
        runtime_code_snapshot_available=False,execution_byte_identity_certified=False,
        provenance_limitation="El manifiesto se añadió después de resolver E1. Se conserva su versión verificada; no se afirma una instantánea contemporánea ni se reconstruye código.",
        supplementary_scripts_status="copias del estado disponible al conservar; no certificadas como ejecutadas en E1")
    write_new_json(destination/"manifiesto_ejecucion.json",manifest)
    # Registra originales que ningún paso posterior de E2 está autorizado a modificar.
    protected = {str(p):sha(p) for directory in (ORIGINAL,FIGURES)
                 for p in directory.rglob("*") if p.is_file()}
    protected.update({str(TR4/"f0_f1.jl"):sha(TR4/"f0_f1.jl")})
    protected.update({str(JULIA/"ejemplos"/n):sha(JULIA/"ejemplos"/n)
                      for n in ("goddard_directo.jl","goddard_indirecto.jl")})
    protected.update({str(PYTHON/"results/Tr4/calibracion/F1/run_20261113_181039"/n):
                      sha(PYTHON/"results/Tr4/calibracion/F1/run_20261113_181039"/n)
                      for n in ("configuracion.json","trayectorias.csv","parametros.csv",
                                "tasas_por_bloques.csv","vacunacion_anual.csv","metricas.csv")})
    write_new_json(EXPERIMENTS/"proteccion_originales.json",protected)
    print("E1 conservado por copias verificadas:",destination,flush=True)

# Congela E2 antes de su ejecución; no reemplaza el perfil E1.
def freeze_e2():
    destination = EXPERIMENTS / "J1" / "E2_inicio_2016"
    if (destination/"manifiesto_pre_ejecucion.json").exists():
        raise RuntimeError("E2 ya tiene una versión congelada; no se sobrescribe")
    snapshot = tomllib.loads((TR4/"pruebas/datos_control_f1.toml").read_text(encoding="utf-8"))
    assert "state_2016" in snapshot
    # Prepara directorios independientes para la nueva ejecución.
    for name in ("codigo","configuracion","resultados","figuras"):
        (destination/name).mkdir(parents=True,exist_ok=True)
    copies = freeze_code(destination/"codigo")
    copies.append(exact_copy(TR4/"pruebas/datos_control_f1.toml",
                             destination/"configuracion/datos_control_f1_original.toml"))
    inputs,mapping = freeze_inputs(destination/"configuracion",snapshot)
    copies += inputs
    write_new_json(destination/"configuracion/rutas_fuentes.json",mapping)
    details=profile("E2_inicio_2016",snapshot)
    assert details["state_initial"] == snapshot["state_2016"]
    write_new_json(destination/"configuracion/perfil.json",details)
    write_new_json(destination/"manifiesto_pre_ejecucion.json",
        dict(experiment_id="E2_inicio_2016",frozen_before_execution=True,
             preservation_time_utc=datetime.now(timezone.utc).isoformat(),
             profile=details,environment=versions(),verified_copies=copies))
    print("E2 congelado antes de ejecutar:",destination,flush=True)

# Verifica todos los originales protegidos después de los trabajos de conservación o control.
def verify_protected():
    original=json.loads((EXPERIMENTS/"proteccion_originales.json").read_text(encoding="utf-8"))
    # Recorre las huellas originales, incluidas las salidas de E1.
    for name,expected in original.items():
        if sha(Path(name)) != expected:
            raise RuntimeError("Se modificó un original protegido: "+name)
    print("Originales protegidos sin cambios:",len(original),flush=True)

# Selecciona una operación explícita de conservación, sin ejecutar optimizaciones.
def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=("preservar_e1","congelar_e2","verificar"))
    args=parser.parse_args()
    if args.operation=="preservar_e1":
        preserve_e1()
    elif args.operation=="congelar_e2":
        freeze_e2()
    else:
        verify_protected()

if __name__=="__main__":
    main()

