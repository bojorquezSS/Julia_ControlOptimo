"""Recupera F1 recalibrado y demografía futura sin modificar Python_HPV."""
from pathlib import Path
from dataclasses import asdict
import hashlib
import json
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
JULIA = HERE.parents[1]
PYTHON = Path(__file__).resolve().parent / '../../../../Python_HPV'
SOURCE = PYTHON / "results/Tr4/calibracion/F1/run_20261113_181039"

# Calcula la huella de un archivo para verificar su conservación.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Convierte escalares y arreglos a valores compatibles con TOML.
def valor(value):
    if hasattr(value, "tolist"):
        value = value.tolist()
    return json.dumps(value, ensure_ascii=False, allow_nan=False)

# Construye la instantánea trazable de la única calibración autorizada.
def main():
    sources = [SOURCE / n for n in ("configuracion.json", "trayectorias.csv", "parametros.csv",
                                    "tasas_por_bloques.csv", "vacunacion_anual.csv", "metricas.csv")]
    sources += [PYTHON / "src/hpv/parameters/demography.py",
                PYTHON / "src/hpv/models/tr4/equations.py",
                PYTHON / "src/hpv/models/demography.py", JULIA / "Tr4/f0_f1.jl",
                JULIA / "ejemplos/goddard_directo.jl", JULIA / "ejemplos/goddard_indirecto.jl",
                JULIA / "Project.toml", JULIA / "Manifest.toml"]
    before = {str(p): sha(p) for p in sources}
    config = json.loads((SOURCE / "configuracion.json").read_text(encoding="utf-8-sig"))
    assert config["vaccination_formulation"] == "weighted_coverage"
    assert config["demography_mode"] == "constant_population_differentiated"
    sys.path.insert(0, str(PYTHON / "src"))
    import numpy as np
    from hpv.parameters.demography import original_inputs
    from hpv.models.tr4.parameters import Tr4Parameters
    from hpv.models.tr4.equations import derivatives
    import csv
    history = list(csv.DictReader((SOURCE / "trayectorias.csv").open(encoding="utf-8-sig", newline="")))
    names = ("Sf", "Vf", "If", "L", "H", "Cf", "Sm", "Im")
    x8 = [float(history[-1][n]) for n in names]
    x2016 = [float(config["initial_state"][n]) for n in names] # Fuente directa: configuracion.json de F1.
    assert x2016 == [float(history[0][n]) for n in names]
    expected = [0.4660384495641281,0.5291278965731175,0.000666221429801198,
                0.003224940062179109,0.0001770202521675523,0.0007654721186061622,
                0.9593820458494631,0.04061795415053822]
    assert x8 == expected and float(history[-1]["t"]) == 8.0
    raw = original_inputs()
    meta = config["provider_segments"][0]["metadata"]
    mC, mCAs, muC = (meta[n] for n in ("mC_train","mCAs_train","muC_external"))
    p = raw.pob
    # Conserva las constantes de mortalidad de F1, sin recalcularlas con 2017–2023.
    df = (p["P45_49_f"]/5 + p["Def_f_15_49"])/p["Nf_datos"]-mC
    dm = (p["P45_49_m"]/5 + p["Def_m_15_49"])/p["Nm_datos"]
    d = p["Def_f_15mas"]/p["Nf_15mas"]-mCAs+muC
    weights = p["P15_19_f"]/p["Nf_datos"]  # Quinquenio completo, sin dividir entre cinco.
    theta = config["parameters"]
    frozen = dict(beta_f=theta["beta_f1"]*theta["a4"], beta_m=theta["beta_m1"]*theta["a4"],
                  PL=theta["PL1"]*theta["b4"], PH=theta["PH1"]*theta["b4"],
                  PrC=theta["PrC1"]*theta["b4"])
    lines = ["schema_version = 1",
             'description = "F1 recalibrado weighted_coverage; constantes F1 y tablas CONAPO 2016–2040"',
             "source_configuration = " + valor(str(SOURCE / "configuracion.json")),
             "source_history = " + valor(str(SOURCE / "trayectorias.csv")),
             "state_2024 = " + valor(x8),
             "state_2016 = " + valor(x2016),
             "state_2016_source = " + valor(str(SOURCE / "configuracion.json")),
             "mC = " + valor(mC), "mCAs = " + valor(mCAs), "muC = " + valor(muC),
             "[theta]"]
    # Guarda todos los parámetros del resultado, evitando selected_start_parameters.
    for key, value in theta.items():
        lines.append(key + " = " + valor(value))
    lines.append("[conditioning]")
    # Conserva los parámetros fijos y las condiciones iniciales de la misma ejecución.
    for key, value in config["conditioning"].items():
        lines.append(key + " = " + valor(value))
    lines.append("[frozen]")
    # Expone las tasas del último bloque como datos, separadas del campo epidemiológico.
    for key, value in frozen.items():
        lines.append(key + " = " + valor(value))
    # Copia los dos proveedores originales de F1 para conservar el calendario anterior a 2024.
    for segment in config["provider_segments"]:
        lines += ["[[historical_segments]]", "years = " + valor(segment["observations"]["years"]),
                  "demographic = " + valor(segment["demographic"]), "k_f = " + valor(segment["k_f"])]
    # Recupera nodos poblacionales y demográficos anuales, incluidos los futuros autorizados.
    for i, year in enumerate(raw.years):
        lines += ["[[demography]]", "year = " + str(int(year)),
                  "J_df = " + valor(df[i]), "J_dm = " + valor(dm[i]), "J_d = " + valor(d[i]),
                  "P15_19_f = " + str(int(p["P15_19_f"][i])),
                  "P15_49_f = " + str(int(p["Nf_datos"][i])),
                  "w_f = " + valor(weights[i])]
    fixed = config["conditioning"]
    # Genera oráculos Python para probar la continuación futura sin integrar ni calibrar.
    for t in (8.0,8.5,9.0,15.5,24.5,25.0):
        i = min(int(t),24)
        j = min(i+1,24)
        frac = min(t-i,1.0)
        q = Tr4Parameters(A_f=0.,A_m=0.,J_df=float(df[i]+frac*(df[j]-df[i])),
            J_dm=float(dm[i]+frac*(dm[j]-dm[i])),J_d=float(d[i]+frac*(d[j]-d[i])),
            **frozen, **{k:fixed[k] for k in ("gamma_f","gamma_m","r_I","r_L","eV")},k_f=0.)
        # Comprueba control nulo, interior y extremo anual con el código Python original.
        for coverage in (0.,.25,.99):
            u = float(-np.log1p(-weights[i]*coverage))
            q = Tr4Parameters(**dict(asdict(q),k_f=u))
            expected_dx = derivatives(x8,q,demography_mode="constant_population_differentiated")
            lines += ["[[python_checks]]", "t = " + valor(t), "u = " + valor(u),
                      "expected = " + valor(expected_dx)]
    after = {str(p): sha(p) for p in sources}
    assert before == after, "Una fuente protegida cambió"
    lines += ["[provenance]", "paths = " + valor(list(before)),
              "sha256 = " + valor(list(before.values()))]
    destination = HERE / "datos_control_f1.toml"
    destination.write_text("\n".join(lines)+"\n",encoding="utf-8")
    print("Datos F1 recuperados; x(8) exacto; fuentes originales sin cambios.", flush=True)

if __name__ == "__main__":
    main()

