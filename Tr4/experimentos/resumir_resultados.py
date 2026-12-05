"""Lee resultados conservados y resume cifras sin simular ni optimizar."""
from pathlib import Path
import csv
import json
import tomllib

ROOT = Path(__file__).resolve().parent
E2 = Path(__file__).resolve().parent / 'J1/E2_inicio_2016/resultados/run_20261127T214752670Z'
COMMON = Path(__file__).resolve().parent / 'J1/comparacion_E1_E2_2024_2040/run_20261127T215101531Z'

# Recupera filas de tablas existentes sin modificar sus archivos.
def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

# Presenta el contenido de interés y conserva toda la precisión disponible en JSON.
def summarize():
    validation = tomllib.loads((E2 / "validacion.toml").read_text(encoding="utf-8-sig"))
    total = validation["independent_cost_integral"]
    parts = validation["cost_components"]
    weights = dict(HPV_f=10., HPV_m=10., LSIL=3., HSIL=3., CC=1.)
    summary = dict(
        controls=rows(E2 / "control_anual.csv"),
        components={name:dict(value=value,percent=100*value/total,
                    accumulated=value/weights[name] if name in weights else None)
                    for name,value in parts.items()},
        validation=validation,
        common_incidence=rows(COMMON / "resultados/incidencias_comunes.csv"),
        common_costs=rows(COMMON / "resultados/costos_comunes.csv"),
        common_controls=rows(COMMON / "resultados/controles_comunes.csv"),
        common_states=rows(COMMON / "resultados/estados_inicio_2024.csv"))
    print(json.dumps(summary,ensure_ascii=False,indent=2))

# Restringe este auxiliar a la consulta de la ejecución explícita.
if __name__=="__main__":
    summarize()

