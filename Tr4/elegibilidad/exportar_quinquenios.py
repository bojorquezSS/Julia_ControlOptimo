"""Exporta las tablas originales a TOML para Julia, sin importar el paquete HPV."""
import ast
import csv
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import tomllib

sys.dont_write_bytecode = True
TR4 = Path(__file__).resolve().parents[1]
PYTHON = TR4.parent.parent / "Python_HPV"


# Calcula huellas binarias de las fuentes originales y de los productos nuevos.
def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# Escribe únicamente archivos nuevos, conservando precisión completa en los CSV.
def csv_nuevo(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


# Recupera, valida y exporta los datos sin modificar ninguno de los módulos Python.
def exportar(output):
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    source = PYTHON / "src/hpv/parameters/demography_quinquenios.py"
    original = source.with_name("demography.py")
    snapshot = TR4 / "pruebas/datos_control_f1.toml"
    sources = {str(p): sha(p) for p in (source, original, snapshot, Path(__file__).resolve())}
    spec = importlib.util.spec_from_file_location("tablas_quinquenales_solo_lectura", source)
    data = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(data)
    data.validar_estructura()
    assert data.ANIOS == tuple(range(2016, 2041))
    assert data.QUINQUENIOS == tuple(f"{a}-{a+4}" for a in range(15, 50, 5))
    discrepancies = data.validar_subtotales()
    tree = ast.parse(original.read_text(encoding="utf-8-sig"))
    counts = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                  and any(isinstance(t, ast.Name) and t.id == "_INPUT_COUNTS" for t in n.targets))
    comparisons, totals, rows, mortality = [], [], [], []
    checks = []
    # Recorre cada sexo y las dos magnitudes; los datos y subtotales se conservan separados.
    for sex, suffix in (("femenino", "f"), ("masculino", "m")):
        # Comprueba todas las sumas y su correspondencia con las series agregadas preexistentes.
        for magnitude, old_key in (("poblacion", f"N{suffix}_datos"), ("defunciones", f"Def_{suffix}_15_49")):
            assert set(data._SUBTOTALES[(sex, magnitude)]) == set(data.ANIOS)
            checks.append(dict(sexo=sex, magnitud=magnitude, anios=25, quinquenios=7,
                               valores=175, discrepancias_subtotal=len(discrepancies[(sex, magnitude)])))
            # Registra cada comparación sin corregir diferencias si aparecieran.
            for i, year in enumerate(data.ANIOS):
                reported = data.subtotal_reportado(sex, magnitude, year)
                comparisons.append(dict(serie=old_key, anio=year, nuevo=reported,
                                        existente=counts[old_key][i], diferencia=reported-counts[old_key][i]))
        # Verifica los dos extremos poblacionales disponibles anteriormente, sin inventar otras comparaciones.
        for group, old_key in (("15-19", f"P15_19_{suffix}"), ("45-49", f"P45_49_{suffix}")):
            # Comprueba los 25 años de cada quinquenio comparable.
            for i, year in enumerate(data.ANIOS):
                value = data.obtener_valor(sex, "poblacion", year, group)
                comparisons.append(dict(serie=old_key, anio=year, nuevo=value,
                                        existente=counts[old_key][i], diferencia=value-counts[old_key][i]))
        # Conserva las 350 parejas población-defunciones de ambos sexos, sin duplicación manual.
        for year in data.ANIOS:
            totals.append(dict(anio=year, sexo=sex,
                               poblacion=data.subtotal_reportado(sex, "poblacion", year),
                               defunciones=data.subtotal_reportado(sex, "defunciones", year)))
            # Calcula únicamente la mortalidad bruta observada por quinquenio; no adopta un ajuste por CC.
            for group in data.QUINQUENIOS:
                pop = data.obtener_valor(sex, "poblacion", year, group)
                deaths = data.obtener_valor(sex, "defunciones", year, group)
                rows.append(dict(anio=year, sexo=sex, quinquenio=group, poblacion=pop, defunciones=deaths))
                mortality.append(dict(anio=year, sexo=sex, quinquenio=group, poblacion=pop,
                                      defunciones=deaths, mortalidad_bruta_por_ano=deaths/pop if pop else "undefined"))
    csv_nuevo(output / "validacion_tablas.csv", checks)
    csv_nuevo(output / "comparacion_demography.csv", comparisons)
    csv_nuevo(output / "mortalidad_bruta_quinquenios.csv", mortality)
    sums_ok = all(not values for values in discrepancies.values())
    agreement = all(r["diferencia"] == 0 for r in comparisons)
    validation = dict(estructura_valida=True, tablas=4, anios=25, quinquenios=7, valores=700,
                      sumas_coinciden=sums_ok, series_comparables_coinciden=agreement,
                      comparaciones=len(comparisons), fuentes_sha256=sources,
                      discrepancias={str(k): v for k, v in discrepancies.items()})
    with (output / "validacion_python.json").open("x", encoding="utf-8") as stream:
        json.dump(validation, stream, ensure_ascii=False, indent=2)
    if not sums_ok or not agreement:
        raise ValueError("Hay discrepancias documentadas; no se habilita la exportación para inicialización")
    raw = tomllib.loads(snapshot.read_text(encoding="utf-8"))
    lines = ["schema_version = 1", "anios = " + json.dumps(list(data.ANIOS)),
             "quinquenios = " + json.dumps(list(data.QUINQUENIOS)),
             "mC_F1 = " + repr(raw["mC"]), "unidades_poblacion = \"personas\"",
             "unidades_defunciones = \"defunciones por año\""]
    # Serializa datos mediante sus nombres originales; no se transcribe ningún valor manualmente.
    for section, records in (("filas", rows), ("totales", totals)):
        # Conserva enteros exactos y cadenas escapadas compatibles con TOML.
        for record in records:
            lines.append(f"[[{section}]]")
            lines.extend(f"{k} = {json.dumps(v, ensure_ascii=False)}" for k, v in record.items())
    lines.append("[fuentes_sha256]")
    lines.extend(json.dumps(p, ensure_ascii=False) + " = " + json.dumps(h) for p, h in sources.items())
    path = output / "tablas_quinquenales.toml"
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write("\n".join(lines)+"\n")
    assert all(sha(p) == h for p, h in sources.items())
    metadata = dict(exportacion=str(path), sha256=sha(path), fuentes_sha256=sources,
                    codigo_exportador=str(Path(__file__).resolve()), valores_transcritos_manualmente=0,
                    fuente_declarada="Tablas transcritas por la usuaria; edición CONAPO no identificada en el módulo",
                    validacion=validation)
    with (output / "manifiesto_exportacion.json").open("x", encoding="utf-8") as stream:
        json.dump(metadata, stream, ensure_ascii=False, indent=2)
    print(json.dumps(validation, ensure_ascii=True))
    print("EXPORT:", path)


# Genera una exportación nueva; no recalcula trayectorias ni ejecuta optimizaciones.
if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Uso: exportar_quinquenios.py carpeta_nueva")
    exportar(sys.argv[1])
