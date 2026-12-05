"""Reorganiza rutas y configuraciones de Tr4 sin ejecutar modelos ni optimizadores."""
from pathlib import Path
import ast
import csv
import hashlib
import io
import json
import os
import re
import sys
import tomllib
import zipfile
from collections import defaultdict
from decimal import Decimal, InvalidOperation
from datetime import datetime, timezone

sys.dont_write_bytecode = True
TR4 = Path(__file__).resolve().parents[1]
AUDITS = TR4 / "organizacion"
NAMES = ("E1_inicio_2024", "E2_inicio_2016", "comparacion_E1_E2_2024_2040", "refinamiento_E2")
MOVES = [(TR4 / "experimentos" / name, TR4 / "experimentos/J1" / name) for name in NAMES]
MOVES += [(TR4 / "figuras" / name, TR4 / "figuras/J1" / name) for name in NAMES[:2]]
TEXT_EXT = {".jl", ".py", ".ps1", ".toml", ".json", ".csv"}


# Calcula huellas binarias; no normaliza ni interpreta resultados científicos.
def digest(payload):
    return hashlib.sha256(payload).hexdigest()


# Traduce únicamente las seis carpetas cuyo traslado fue autorizado.
def mapped(path):
    path = Path(os.path.abspath(path))
    # Conserva la ruta relativa interna completa de cada carpeta trasladada.
    for source, target in MOVES:
        if path == source or source in path.parents:
            return target / path.relative_to(source)
    return path


# Guarda metadatos nuevos con codificación explícita y sin sobrescribir archivos existentes.
def write_json(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, ensure_ascii=False, indent=2)
        stream.write("\n")


# Captura todos los originales y una copia ZIP verificada antes de mover carpetas.
def snapshot():
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    audit = AUDITS / ("run_" + stamp)
    audit.mkdir(parents=True, exist_ok=False)
    files = sorted(p for p in TR4.rglob("*") if p.is_file() and AUDITS not in p.parents)
    inventory = []
    with zipfile.ZipFile(audit / "originales.zip", "x", zipfile.ZIP_DEFLATED) as archive:
        # Conserva bytes originales de código, manifiestos, resultados y figuras.
        for path in files:
            payload = path.read_bytes()
            relative = path.relative_to(TR4).as_posix()
            archive.writestr(relative, payload)
            inventory.append(dict(old_path=str(path), new_path=str(mapped(path)), relative=relative,
                                  sha256=digest(payload), size=len(payload)))
    with zipfile.ZipFile(audit / "originales.zip") as archive:
        # Verifica la copia de resguardo antes de autorizar cualquier traslado.
        for row in inventory:
            assert digest(archive.read(row["relative"])) == row["sha256"], row["relative"]
    write_json(audit / "inventario_inicial.json", inventory)
    write_json(audit / "traslados.json", [dict(source=str(a), target=str(b)) for a, b in MOVES])
    print(audit, flush=True)


# Extrae una función Julia completa junto con su comentario anterior, sin reescribir su cuerpo.
def function_span(text, name):
    start = re.search(r"(?m)^function " + re.escape(name) + r"(?=\(|\s)", text)
    if start is None:
        raise ValueError("Función Julia ausente: " + name)
    end = re.search(r"(?m)^end(?:[ \t]*#[^\r\n]*)?[ \t]*$", text[start.end():])
    if end is None:
        raise ValueError("Cierre Julia ausente: " + name)
    first = start.start()
    previous = text[:first].splitlines(keepends=True)
    # Recupera únicamente los comentarios contiguos, sin incluir otra definición.
    while previous and previous[-1].lstrip().startswith("#"):
        first -= len(previous.pop())
    last = start.end() + end.end()
    return first, last, text[first:last]


# Traslada definiciones literales a la configuración correspondiente y deja un include.
def extract_functions(text, names):
    chunks = [function_span(text, name) for name in names]
    result = text
    # Elimina desde el final para mantener los desplazamientos del texto original.
    for first, last, _ in sorted(chunks, reverse=True):
        result = result[:first] + result[last:]
    return result, "\n\n".join(chunk for _, _, chunk in chunks) + "\n"


# Registra escrituras de organización y conserva todos sus originales dentro del ZIP.
def save_text(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(text.encode("utf-8"))


# Obtiene texto original directamente de la copia inmutable anterior al traslado.
def original_text(archive, relative):
    return archive.read(relative).decode("utf-8-sig").replace("\r\n", "\n")


# Separa las configuraciones existentes sin introducir pesos, controles o métodos nuevos.
def organize_configurations(audit):
    config = TR4 / "configuracion_control"
    j1, j2 = config / "J1", config / "J2"
    j1.mkdir(parents=True, exist_ok=True)
    j2.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(audit / "originales.zip") as archive:
        root_cfg = original_text(archive, "configuracion_control.jl")
        cfg_j1 = root_cfg.replace('joinpath(@__DIR__,"pruebas","datos_control_f1.toml")', 'joinpath(@__DIR__, "datos_f1.toml")')
        cfg_j1 = cfg_j1.replace('base = joinpath(@__DIR__, "experimentos")', 'base = joinpath(@__DIR__, "..", "..", "experimentos", "J1")')
        cfg_j1 = cfg_j1.replace('perfil = TOML.parsefile(joinpath(raiz, "configuracion", "perfil.toml"))',
            'perfil = TOML.parsefile(joinpath(@__DIR__, id == :E1 ? "E1_inicio_2024" : "E2_inicio_2016", "perfil.toml"))')
        save_text(j1 / "configuracion_control.jl", cfg_j1)
        save_text(TR4 / "configuracion_control.jl", '# Conserva la ruta de entrada anterior; la configuración canónica de J1 está separada.\ninclude(joinpath(@__DIR__, "configuracion_control", "J1", "configuracion_control.jl"))\n')
        # Conserva una instantánea independiente de los mismos datos F1 para cada formulación.
        for folder in (j1, j2):
            (folder / "datos_f1.toml").write_bytes(archive.read("pruebas/datos_control_f1.toml"))
        # Copia los perfiles seleccionados sin cambiar números ni sustituir los archivos históricos.
        for name in NAMES[:2]:
            source = TR4 / "experimentos/J1" / name
            selected = source if name.startswith("E1") else source / "refinamientos/malla_4/run_20261127T230228745842Z"
            destination = j1 / name
            destination.mkdir(exist_ok=True)
            # Mantiene ambas representaciones del perfil aceptado, cuando existen.
            for suffix in ("toml", "json"):
                file = selected / "configuracion" / ("perfil." + suffix)
                if file.exists():
                    (destination / file.name).write_bytes(file.read_bytes())
            if name.startswith("E2"):
                (destination / "refinamiento.toml").write_bytes((selected / "configuracion/refinamiento.toml").read_bytes())
        main_j1 = original_text(archive, "tr4_control_directo.jl")
        math_names = ("flujos_nuevos", "componentes_costo", "dinamica_mayer", "construir_problema")
        reduced, problem = extract_functions(main_j1, math_names)
        reduced = reduced.replace('include("configuracion_control.jl")', 'include(joinpath(@__DIR__, "configuracion_control", "J1", "configuracion_control.jl"))')
        reduced = reduced.replace('# Los auxiliares contienen infraestructura;', 'include(joinpath(@__DIR__, "configuracion_control", "J1", "problema_control.jl"))\n\n# Los auxiliares contienen infraestructura;')
        save_text(j1 / "problema_control.jl", '# Conserva literalmente los flujos, el objetivo y las restricciones originales de J1.\n' + problem)
        save_text(TR4 / "tr4_control_directo.jl", reduced)
        fixed = original_text(archive, "experimentos/J2/E1_inicio_2024/j2_controles_fijos.jl")
        constants = re.search(r"(?ms)^const ANIOS =.*?^const OPCIONES =[^\n]*", fixed)
        fixed_constants = constants.group()
        fixed = fixed[:constants.start()] + fixed[constants.end():]
        fixed, body = extract_functions(fixed, ("referencia_anual", "tasa_aplicada", "validar_controles", "flujos_j2", "dinamica_diagnostica!"))
        fixed = fixed.replace('include(joinpath(RAIZ_TR4, "configuracion_control.jl"))', 'include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "datos_f1.jl"))')
        fixed = fixed.replace('using .Tr4Configuracion\n', 'using .Tr4Configuracion\ninclude(joinpath(RAIZ_TR4, "configuracion_control", "J2", "configuracion_control.jl"))\n')
        save_text(j2 / "configuracion_control.jl", '# Conserva las definiciones originales de J2-E1; se incluye dentro de Tr4J2E1.\n' + fixed_constants + "\n\n" + body)
        save_text(TR4 / "experimentos/J2/E1_inicio_2024/j2_controles_fijos.jl", fixed)
        # Separa únicamente el acceso a F1; las fórmulas de los proveedores permanecen literales.
        data_functions = []
        for name in ("leer_historia", "verificar_fuentes", "cargar_datos", "indice_anual", "tasas_control", "parametros_control", "estado_inicio"):
            data_functions.append(function_span(root_cfg, name)[2])
        loader = data_functions[2]
        first = loader.index('    0 < cfg.c_max')
        last = loader.index('    raw = TOML.parsefile')
        data_functions[2] = loader[:first] + loader[last:]
        header = '''module Tr4Configuracion
using TOML, SHA
using ..Tr4F0F1
export ConfiguracionControl, cargar_datos, tasas_control, parametros_control,
       indice_anual, estado_inicio, verificar_fuentes, años_control

# Mantiene el calendario y la entrada F1 de J2 sin importar las decisiones de control de J1.
Base.@kwdef struct ConfiguracionControl
    año_inicio::Int = 2024
    año_terminal::Int = 2041
    instantanea::String = joinpath(@__DIR__, "datos_f1.toml")
end

# Conserva los auxiliares de nombres y calendario del proveedor original.
a_namedtuple(d) = (; (Symbol(k)=>v for (k,v) in d)...)
años_control(cfg) = cfg.año_inicio:(cfg.año_terminal-1)

'''
        save_text(j2 / "datos_f1.jl", header + "\n\n".join(data_functions) + "\nend\n")
        opt_path = TR4 / "experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl"
        optimizer = original_text(archive, "experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl")
        optimizer, problem2 = extract_functions(optimizer, ("dinamica_mayer", "construir_problema"))
        optimizer, numerical = extract_functions(optimizer, ("preparar_nlp", "resolver"))
        constants2 = re.search(r"(?ms)^const UMBRAL_REFERENCIA =.*?^const TOL_ESTADO =[^\n]*", optimizer)
        values2 = constants2.group()
        optimizer = optimizer[:constants2.start()] + optimizer[constants2.end():]
        optimizer = optimizer.replace('const ETAPA2 =', 'include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "problema_optimo.jl"))\ninclude(joinpath(RAIZ_TR4, "configuracion_control", "J2", "discretizacion_optimizacion.jl"))\nconst ETAPA2 =', 1)
        save_text(j2 / "problema_optimo.jl", '# Conserva el problema original; se incluye dentro de OptimizacionJ2E1.\n' + problem2)
        save_text(j2 / "discretizacion_optimizacion.jl", '# Conserva tolerancias, inicialización, colocación e Ipopt originales de J2-E1.\n' + values2 + "\n\n" + numerical)
        save_text(opt_path, optimizer)
        # Conserva fuentes originales legibles para la comparación estática de definiciones.
        reference = audit / "referencia"
        reference.mkdir(exist_ok=True)
        for name, relative in (("j1_configuracion.jl", "configuracion_control.jl"), ("j1_problema.jl", "tr4_control_directo.jl"),
            ("j2_fijos.jl", "experimentos/J2/E1_inicio_2024/j2_controles_fijos.jl"),
            ("j2_optimizacion.jl", "experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl")):
            (reference / name).write_bytes(archive.read(relative))


# Actualiza rutas textuales explícitas, conservando sus separadores y el contenido numérico.
def replace_explicit(text):
    text = re.sub(r"(experimentos(?P<s>\\+|/+))(?P<n>" + "|".join(NAMES) + r")(?=[\\/\"'])",
                  lambda m: m[1] + "J1" + m["s"] + m["n"], text)
    text = re.sub(r"(figuras(?P<s>\\+|/+))(?P<n>E[12]_inicio_20(?:24|16))(?=[\\/\"'])",
                  lambda m: m[1] + "J1" + m["s"] + m["n"], text)
    # Reconoce componentes literales consecutivos de joinpath y expresiones Path.
    text = re.sub(r'("experimentos"\s*,\s*)("(?:' + "|".join(NAMES) + r')")', r'\1"J1", \2', text)
    text = re.sub(r'("figuras"\s*,\s*)("E[12]_inicio_20(?:24|16)")', r'\1"J1", \2', text)
    return text


# Remapea prefijos literales de joinpath según la ubicación anterior y posterior del archivo.
def rewrite_julia_relative(text, old_file, new_file):
    pattern = re.compile(r'joinpath\(@__DIR__\s*((?:,\s*"[^"\n]*")+)')
    # Mantiene los argumentos dinámicos finales y solo sustituye el prefijo de ruta conocido.
    def translate(match):
        parts = re.findall(r'"([^"\n]*)"', match[1])
        old_target = old_file.parent.joinpath(*parts).resolve()
        target = mapped(old_target)
        current_target = new_file.parent.joinpath(*parts).resolve()
        if current_target == target:
            return match.group()
        relative = os.path.relpath(target, new_file.parent)
        return 'joinpath(@__DIR__' + ''.join(', ' + json.dumps(p, ensure_ascii=False) for p in Path(relative).parts)
    return pattern.sub(translate, text)


# Evalúa exclusivamente expresiones estáticas de rutas Python; nunca importa scripts del proyecto.
def eval_path(node, file, env):
    if isinstance(node, ast.Name):
        return str(file) if node.id == "__file__" else env.get(node.id)
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Attribute):
        value = eval_path(node.value, file, env)
        if isinstance(value, Path) and node.attr == "parent":
            return value.parent
        if isinstance(value, Path) and node.attr == "parents":
            return value.parents
    if isinstance(node, ast.Subscript):
        value = eval_path(node.value, file, env)
        index = eval_path(node.slice, file, env)
        if value is not None and isinstance(index, int):
            return value[index]
    if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
        left, right = eval_path(node.left, file, env), eval_path(node.right, file, env)
        if isinstance(left, Path) and isinstance(right, str):
            return left / right
    if isinstance(node, ast.Call):
        if isinstance(node.func, ast.Name) and node.func.id == "Path" and len(node.args) == 1:
            value = eval_path(node.args[0], file, env)
            return Path(value) if isinstance(value, (str, Path)) else None
        if isinstance(node.func, ast.Attribute) and node.func.attr == "resolve" and not node.args:
            value = eval_path(node.func.value, file, env)
            return value.resolve() if isinstance(value, Path) else None
    return None


# Corrige raíces Python afectadas por el nivel J1 añadido, sin ejecutar sus módulos.
def rewrite_python_roots(text, old_file, new_file):
    tree = ast.parse(text)
    old_env, new_env, edits = {}, {}, []
    lines = text.splitlines(keepends=True)
    offsets = [0]
    for line in lines:
        offsets.append(offsets[-1] + len(line.encode("utf-8")))
    # Solo modifica asignaciones superiores de rutas evaluables de forma estática.
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1 or not isinstance(node.targets[0], ast.Name):
            continue
        key = node.targets[0].id
        try:
            old_value = eval_path(node.value, old_file, old_env)
            new_value = eval_path(node.value, new_file, new_env)
        except (TypeError, ValueError, IndexError):
            continue
        if isinstance(old_value, Path) and old_value.is_absolute():
            desired = mapped(old_value)
            old_env[key] = old_value
            new_env[key] = desired
            if isinstance(new_value, Path) and new_value != desired:
                rel = os.path.relpath(desired, new_file.parent).replace("\\", "/")
                expression = 'Path(__file__).resolve().parent / ' + repr(rel)
                value = node.value
                edits.append((offsets[value.lineno - 1] + value.col_offset,
                              offsets[value.end_lineno - 1] + value.end_col_offset, expression.encode("utf-8")))
        elif old_value is not None:
            old_env[key], new_env[key] = old_value, new_value
    payload = text.encode("utf-8")
    # Aplica los cambios desde el final para respetar las posiciones UTF-8 del AST.
    for first, last, replacement in sorted(edits, reverse=True):
        payload = payload[:first] + replacement + payload[last:]
    return payload.decode("utf-8")


# Reorganiza definiciones y referencias; no mueve carpetas ni ejecuta experimentos.
def migrate(audit):
    inventory = json.loads((audit / "inventario_inicial.json").read_text(encoding="utf-8"))
    organize_configurations(audit)
    records = {Path(row["new_path"]): row for row in inventory}
    # Ajusta primero las rutas relativas del código original que cambió de profundidad.
    for file, row in records.items():
        if file.suffix.lower() not in {".jl", ".py", ".ps1"}:
            continue
        old_file = Path(row["old_path"])
        payload = file.read_bytes()
        text = payload.decode("utf-8-sig")
        if file.suffix == ".jl" and file not in {
            TR4 / "tr4_control_directo.jl", TR4 / "configuracion_control.jl",
            TR4 / "experimentos/J2/E1_inicio_2024/j2_controles_fijos.jl",
            TR4 / "experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl"}:
            text = rewrite_julia_relative(text, old_file, file)
        elif file.suffix == ".py":
            text = rewrite_python_roots(text, old_file, file)
        elif file.suffix == ".ps1" and old_file != file:
            # Reconoce raíces relativas del lanzador sin cambiar argumentos científicos.
            def translate(match):
                target = mapped(old_file.parent.joinpath(match[1]).resolve())
                return "Join-Path $PSScriptRoot '" + os.path.relpath(target, file.parent) + "'"
            text = re.sub(r"Join-Path \$PSScriptRoot '([^']+)'", translate, text)
        if text != payload.decode("utf-8-sig"):
            save_text(file, text)
    # Remapea referencias explícitas en código, configuraciones, manifiestos e inventarios.
    for file in sorted(TR4.rglob("*")):
        if not file.is_file() or AUDITS in file.parents or file.suffix.lower() not in TEXT_EXT:
            continue
        payload = file.read_bytes()
        try:
            text = payload.decode("utf-8-sig")
        except UnicodeDecodeError:
            continue
        changed = replace_explicit(text)
        if changed != text:
            save_text(file, changed)
    # Corrige los consumidores con un identificador dinámico de experimento.
    graphics = TR4 / "graficar_control.jl"
    text = graphics.read_text(encoding="utf-8")
    text = text.replace('joinpath(@__DIR__,"figuras",experimento,', 'joinpath(@__DIR__,"figuras","J1",experimento,')
    save_text(graphics, text)
    for name in ("comparar_experimentos.jl", "instalar_reproduccion.py", "preparar_e2.py", "preservar_experimentos.py", "resumir_resultados.py", "verificacion_final.py"):
        path = TR4 / "experimentos" / name
        if not path.exists():
            continue
        text = path.read_text(encoding="utf-8-sig")
        if path.suffix == ".jl":
            text = re.sub(r'(joinpath\(@__DIR__,\s*)("(?:' + "|".join(NAMES) + r')")', r'\1"J1",\2', text)
        else:
            text = text.replace('ROOT / identifier', 'ROOT / "J1" / identifier')
            # Mantiene las rutas locales de lectura y escritura dentro de J1.
            for identifier in NAMES:
                text = text.replace('ROOT / "' + identifier + '"', 'ROOT / "J1" / "' + identifier + '"')
        save_text(path, text)
    print("Configuraciones y rutas reorganizadas", flush=True)


# Reconoce los archivos actuales de código y metadatos sin recorrer las copias de resguardo.
def live_text_files():
    return sorted(p for p in TR4.rglob("*") if p.is_file() and AUDITS not in p.parents
                  and p.suffix.lower() in TEXT_EXT)


# Conserva el estado intermedio para actualizar huellas solo a partir de cambios posteriores.
def capture_hash_state(audit):
    original = json.loads((audit / "inventario_inicial.json").read_text(encoding="utf-8"))
    paths = {Path(row["new_path"]) for row in original}
    paths.update(p for p in (TR4 / "configuracion_control").rglob("*") if p.is_file())
    state = {str(path): digest(path.read_bytes()) for path in sorted(paths)}
    target = audit / ("estado_huellas_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ") + ".json")
    write_json(target, state)
    return state


# Corrige las dependencias auxiliares y mantiene las carpetas J2 existentes dentro de su inventario.
def adjust_auxiliaries(audit):
    capture_hash_state(audit)
    file = TR4 / "experimentos/preservar_experimentos.py"
    text = file.read_text(encoding="utf-8")
    # Conserva la carpeta común de auxiliares y dirige los experimentos nuevos a J1.
    for name in NAMES[:2]:
        text = text.replace('EXPERIMENTS / "' + name + '"', 'EXPERIMENTS / "J1" / "' + name + '"')
    text = text.replace('    files += [p for p in (TR4 / "pruebas").rglob("*")',
        '    # Conserva también las dependencias de configuración separadas.\n'
        '    files += [p for p in (TR4 / "configuracion_control").rglob("*") if p.is_file()]\n'
        '    files += [p for p in (TR4 / "pruebas").rglob("*")')
    save_text(file, text)
    file = TR4 / "experimentos/J1/refinamiento_E2/preparar_refinamiento.py"
    text = file.read_text(encoding="utf-8").replace('EXPERIMENTS / "E1_inicio_2024"', 'EXPERIMENTS / "J1" / "E1_inicio_2024"')
    save_text(file, text)
    # Repara los includes de las pruebas copiadas que antes dependían de la posición del núcleo común.
    for file in (TR4 / "experimentos/J1").rglob("regresion_e1_e2.jl"):
        text = file.read_text(encoding="utf-8")
        targets = (("codigo", "tr4_control_directo.jl"), ("configuracion", "datos_control_f1_original.toml"))
        # Calcula cada dependencia desde su nueva ubicación real, sin tocar ninguna prueba matemática.
        for parts in targets:
            target = TR4 / "experimentos/J1/E1_inicio_2024"
            target = target.joinpath(*parts)
            replacement = 'joinpath(@__DIR__' + ''.join(', ' + json.dumps(p, ensure_ascii=False)
                for p in Path(os.path.relpath(target, file.parent)).parts) + ')'
            pattern = r'joinpath\(@__DIR__\s*(?:,\s*"[^"\n]*")*?,\s*"E1_inicio_2024"\s*,\s*"' + parts[0] + r'"\s*,\s*"' + re.escape(parts[1]) + r'"\s*\)'
            text = re.sub(pattern, lambda m: replacement, text)
        save_text(file, text)
    # Conserva las figuras J2 preexistentes en los inventarios vivos sin cambiar sus bytes.
    original = json.loads((audit / "inventario_inicial.json").read_text(encoding="utf-8"))
    figures = [Path(row["new_path"]) for row in original if row["relative"].startswith("figuras/J2/")]
    for file in (TR4 / "experimentos/J2/E1_inicio_2024/preservacion_inicial.toml",
                 TR4 / "experimentos/J2/E1_inicio_2024/optimizacion/preservacion_etapa3.toml"):
        text = file.read_text(encoding="utf-8")
        document = tomllib.loads(text)
        paths, hashes = document["paths"], document["sha256"]
        # Añade únicamente archivos que ya existían al iniciar esta reorganización.
        for path in figures:
            if str(path) not in paths:
                paths.append(str(path))
                hashes.append(digest(path.read_bytes()))
        text = re.sub(r'(?m)^paths = \[[^\r\n]*\]', lambda m: 'paths = ' + json.dumps(paths, ensure_ascii=False), text)
        text = re.sub(r'(?m)^sha256 = \[[^\r\n]*\]', lambda m: 'sha256 = ' + json.dumps(hashes), text)
        save_text(file, text)
    print("Auxiliares y dependencias ajustados", flush=True)


# Localiza una referencia de manifiesto sin interpretar expresiones de código.
def manifest_path(file, value):
    candidate = Path(value)
    if candidate.is_absolute():
        return candidate.resolve()
    base = file.parent.parent if file.name == "huellas_archivo.toml" and file.parent.name == "configuracion" else file.parent
    return (base / candidate).resolve()


# Repara por posición las listas TOML de rutas y huellas cuando copias idénticas tomaron rutas distintas.
def repair_toml_arrays(file, text, previous, current, original):
    paired = {"sha256": "paths", "archive_sha256": "archive_paths", "code_sha256": "code_paths",
        "result_sha256": "result_paths", "figure_sha256": "figure_paths", "source_sha256": "source_paths"}
    records, tables, section = [], {}, ""
    # Conserva posiciones textuales para no serializar ni redondear el resto del documento.
    for match in re.finditer(r'(?m)^\[([^\]\r\n]+)\][ \t]*$|^"?(\w+)"?[ \t]*=[ \t]*(\[[^\r\n]*\])', text):
        if match[1]:
            section = match[1]
        else:
            key = match[2]
            try:
                value = tomllib.loads("value = " + match[3])["value"]
            except tomllib.TOMLDecodeError:
                continue
            tables.setdefault(section, {})[key] = (value, match.start(3), match.end(3))
    # Comprueba las huellas contra el archivo concreto, evitando sustituciones ambiguas entre copias.
    for table in tables.values():
        for hash_key, path_key in paired.items():
            if hash_key not in table or path_key not in table:
                continue
            paths = table[path_key][0]
            values, first, last = table[hash_key]
            if len(paths) != len(values) or not all(isinstance(v, str) for v in values + paths):
                continue
            new = list(values)
            for i, (path, expected) in enumerate(zip(paths, values)):
                target = manifest_path(file, path)
                if target in current and expected in {previous.get(target), original.get(target)}:
                    new[i] = current[target]
            if new != values:
                records.append((first, last, json.dumps(new)))
    for first, last, replacement in sorted(records, reverse=True):
        text = text[:first] + replacement + text[last:]
    return text


# Integra las carpetas nuevas en los resguardos vivos y excluye únicamente el archivo de auditoría.
def finish_routes(audit):
    fixed_validation = TR4 / "experimentos/J2/E1_inicio_2024/validacion_fija.jl"
    text = fixed_validation.read_text(encoding="utf-8")
    text = text.replace('excluded = normpath(joinpath(@__DIR__, ".."))',
        'excluded = normpath(joinpath(@__DIR__, ".."))\n    audit_root = normpath(joinpath(RAIZ_TR4, "organizacion"))')
    text = text.replace('            relative = relpath(folder, excluded)',
        '            # La copia de auditoría no forma parte de las fuentes científicas.\n'
        '            audit_relative = relpath(folder, audit_root)\n'
        '            (audit_relative == "." || first(splitpath(audit_relative)) != "..") && continue\n'
        '            relative = relpath(folder, excluded)')
    save_text(fixed_validation, text)
    opt = TR4 / "experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl"
    text = opt.read_text(encoding="utf-8")
    text = text.replace('(@__DIR__, RAIZ_FIGURAS))', '(@__DIR__, RAIZ_FIGURAS, joinpath(RAIZ_TR4, "organizacion")))')
    save_text(opt, text)
    critical = sorted(p for p in (TR4 / "configuracion_control").rglob("*") if p.is_file())
    baseline_paths = [TR4 / "experimentos/J2/E1_inicio_2024/preservacion_inicial.toml",
        TR4 / "experimentos/J2/E1_inicio_2024/optimizacion/preservacion_etapa3.toml"]
    # Añade las dependencias canónicas nuevas sin retirar ninguna fuente protegida anterior.
    for file in baseline_paths:
        text = file.read_text(encoding="utf-8")
        document = tomllib.loads(text)
        paths, hashes = document["paths"], document["sha256"]
        # Cada configuración nueva queda cubierta por las mismas verificaciones de integridad.
        for path in critical:
            if str(path) not in paths:
                paths.append(str(path))
                hashes.append(digest(path.read_bytes()))
        text = re.sub(r'(?m)^paths = \[[^\r\n]*\]', lambda m: 'paths = ' + json.dumps(paths, ensure_ascii=False), text)
        text = re.sub(r'(?m)^sha256 = \[[^\r\n]*\]', lambda m: 'sha256 = ' + json.dumps(hashes), text)
        save_text(file, text)
    # El lanzador compartido también puede localizar el núcleo cuando se carga desde su plantilla.
    launcher = TR4 / "experimentos/lanzador_experimento.jl"
    text = launcher.read_text(encoding="utf-8")
    text = text.replace('include("tr4_control_directo.jl")',
        '# Localiza el núcleo tanto en una copia de experimento como en la plantilla compartida.\n'
        'include(isfile(joinpath(@__DIR__, "tr4_control_directo.jl")) ?\n'
        '    joinpath(@__DIR__, "tr4_control_directo.jl") : joinpath(@__DIR__, "..", "tr4_control_directo.jl"))')
    text = text.replace('environment = TOML.parsefile(joinpath(@__DIR__,"Manifest.toml"))',
        'environment_path = isfile(joinpath(@__DIR__, "Manifest.toml")) ? joinpath(@__DIR__, "Manifest.toml") :\n'
        '        joinpath(@__DIR__, "..", "..", "Manifest.toml")\n'
        '    environment = TOML.parsefile(environment_path)')
    save_text(launcher, text)
    write_json(audit / "configuraciones_canonicas.json", [str(p) for p in critical])
    print("Rutas y resguardos preparados", flush=True)


# Propaga las huellas exclusivamente de archivos que cambiaron por esta reorganización registrada.
def update_hashes(audit):
    inventory = json.loads((audit / "inventario_inicial.json").read_text(encoding="utf-8"))
    original = {Path(row["new_path"]): row["sha256"] for row in inventory}
    states = sorted(audit.glob("estado_huellas_*.json"))
    previous = ({Path(path): value for path, value in json.loads(states[-1].read_text(encoding="utf-8")).items()}
                if states else dict(original))
    # Los archivos canónicos son nuevos; su primera versión se toma como base de esta propagación.
    for path in (TR4 / "configuracion_control").rglob("*"):
        if path.is_file():
            previous.setdefault(path, digest(path.read_bytes()))
    passes, ambiguous = [], {}
    # Los manifiestos forman una cadena de procedencia; se actualiza hasta que todas sus huellas estabilizan.
    for iteration in range(40):
        current = {path: digest(path.read_bytes()) for path in previous}
        transitions = defaultdict(set)
        # Distingue copias idénticas que hayan requerido cambios de rutas diferentes.
        for path, old in previous.items():
            transitions[old].add(current[path])
        replacements = {old: next(iter(values)) for old, values in transitions.items()
                        if len(values) == 1 and next(iter(values)) != old}
        ambiguous.update({old: sorted(values) for old, values in transitions.items() if len(values) > 1})
        changed = 0
        # Solo cambia literales SHA-256; los números científicos y los registros del optimizador se conservan.
        for path in live_text_files():
            payload = path.read_bytes()
            text = payload.decode("utf-8-sig")
            repaired = repair_toml_arrays(path, text, previous, current, original) if path.suffix == ".toml" else text
            updated = re.sub(r'(?<![0-9a-fA-F])[0-9a-fA-F]{64}(?![0-9a-fA-F])',
                lambda m: replacements.get(m.group().lower(), m.group()), repaired)
            if updated != text:
                save_text(path, updated)
                changed += 1
        passes.append(dict(iteration=iteration, hash_transitions=len(replacements), changed_files=changed))
        print("Huellas, pasada", iteration, ":", changed, "archivos actualizados", flush=True)
        previous = current
        if changed == 0:
            break
    else:
        raise RuntimeError("La cadena de huellas no estabilizó; revisar dependencias")
    write_json(audit / ("propagacion_huellas_" + datetime.now(timezone.utc).strftime("%H%M%S%f") + ".json"),
               dict(passes=passes, ambiguous=ambiguous))
    capture_hash_state(audit)
    print("Huellas estabilizadas:", len(passes), "pasadas; ambigüedades:", len(ambiguous), flush=True)


# Recupera los números de metadatos sin confundir cadenas de rutas o huellas con parámetros.
def numeric_values(value):
    if isinstance(value, (bool, int, float)):
        return [value]
    if isinstance(value, list):
        return [v for item in value for v in numeric_values(item)]
    if isinstance(value, dict):
        return [v for item in value.values() for v in numeric_values(item)]
    return []


# Compara celdas numéricas de CSV exactamente, sin redondear ni recalcular resultados.
def csv_numbers(payload):
    rows = csv.reader(io.StringIO(payload.decode("utf-8-sig")))
    numbers = []
    # Mantiene posición y texto de cada valor numérico para detectar cualquier edición accidental.
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            try:
                Decimal(value)
            except InvalidOperation:
                continue
            numbers.append((i, j, value))
    return numbers


# Verifica resultados y definiciones mediante lectura, sintaxis y comparación de los originales.
def validate_files(audit):
    inventory = json.loads((audit / "inventario_inicial.json").read_text(encoding="utf-8"))
    changed, failures, unchanged, scientific, j2_structure = [], [], 0, 0, 0
    with zipfile.ZipFile(audit / "originales.zip") as archive:
        # Comprueba que todos los archivos originales sigan presentes en su ubicación final.
        for row in inventory:
            path = Path(row["new_path"])
            if not path.is_file():
                failures.append("Falta " + str(path))
                continue
            payload = path.read_bytes()
            old = archive.read(row["relative"])
            if row["relative"].startswith(("experimentos/J2/", "figuras/J2/")):
                assert path == Path(row["old_path"])
                j2_structure += 1
            if digest(payload) == row["sha256"]:
                unchanged += 1
            else:
                changed.append(dict(old_path=row["old_path"], new_path=str(path),
                    before_sha256=row["sha256"], after_sha256=digest(payload)))
            if path.suffix.lower() in {".png", ".pdf", ".npz", ".npy", ".mat", ".log", ".txt"}:
                scientific += 1
                if payload != old:
                    failures.append("Cambió un resultado binario o registro: " + str(path))
            elif path.suffix == ".csv":
                scientific += 1
                if csv_numbers(payload) != csv_numbers(old):
                    failures.append("Cambiaron celdas numéricas CSV: " + str(path))
            elif path.suffix in {".toml", ".json"}:
                loader = tomllib.loads if path.suffix == ".toml" else json.loads
                try:
                    before = loader(old.decode("utf-8-sig"))
                    after = loader(payload.decode("utf-8-sig"))
                    if numeric_values(before) != numeric_values(after):
                        failures.append("Cambiaron números o banderas en metadatos: " + str(path))
                except (ValueError, tomllib.TOMLDecodeError) as error:
                    failures.append(str(path) + ": " + str(error))
    syntax = []
    # Analiza sintaxis Python y formatos de configuración sin importar ni ejecutar scripts científicos.
    for path in live_text_files():
        try:
            text = path.read_text(encoding="utf-8-sig")
            if path.suffix == ".py":
                ast.parse(text, filename=str(path))
            elif path.suffix == ".toml":
                tomllib.loads(text)
            elif path.suffix == ".json":
                json.loads(text)
            else:
                continue
            syntax.append(str(path))
        except (SyntaxError, ValueError) as error:
            failures.append(str(path) + ": " + str(error))
    math_proofs = []
    # Contrasta literalmente los cuerpos originales trasladados a las carpetas de configuración.
    definitions = (
        ("j1_problema.jl", "J1/problema_control.jl", ("flujos_nuevos", "componentes_costo", "dinamica_mayer", "construir_problema")),
        ("j2_fijos.jl", "J2/configuracion_control.jl", ("referencia_anual", "tasa_aplicada", "validar_controles", "flujos_j2", "dinamica_diagnostica!")),
        ("j2_optimizacion.jl", "J2/problema_optimo.jl", ("dinamica_mayer", "construir_problema")),
        ("j2_optimizacion.jl", "J2/discretizacion_optimizacion.jl", ("preparar_nlp", "resolver")))
    for reference, canonical, names in definitions:
        old_text = (audit / "referencia" / reference).read_text(encoding="utf-8-sig").replace("\r\n", "\n")
        new_text = (TR4 / "configuracion_control" / canonical).read_text(encoding="utf-8-sig")
        # Los comentarios y rutas no forman parte de las expresiones matemáticas comparadas.
        for name in names:
            a = function_span(old_text, name)[2]
            b = function_span(new_text, name)[2]
            a = a[a.index("function "):]
            b = b[b.index("function "):]
            accepted = a == b
            math_proofs.append(dict(function=name, canonical=canonical, identical=accepted))
            if not accepted:
                failures.append("Cambió el cuerpo de " + canonical + ":" + name)
    moved = json.loads((audit / "reporte_traslados.json").read_text(encoding="utf-8-sig"))
    report = dict(accepted=not failures, original_files=len(inventory), unchanged_bytes=unchanged,
        moved_files=sum(row["files"] for row in moved), checked_scientific_files=scientific,
        J2_paths_preserved=j2_structure, metadata_or_code_changed=len(changed),
        syntax_files_checked=len(syntax), math_definitions=math_proofs, failures=failures,
        simulations_executed=False, optimizers_executed=False)
    destination = audit / ("verificacion_archivos_" + datetime.now(timezone.utc).strftime("%H%M%S%f") + ".json")
    write_json(destination, report)
    write_json(audit / ("cambios_" + datetime.now(timezone.utc).strftime("%H%M%S%f") + ".json"), changed)
    print(json.dumps(report, ensure_ascii=True, indent=2), flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    if sys.argv[1] == "snapshot":
        snapshot()
    elif sys.argv[1] == "migrate":
        migrate(Path(sys.argv[2]).resolve())
    elif sys.argv[1] == "finish":
        finish_routes(Path(sys.argv[2]).resolve())
    elif sys.argv[1] == "hashes":
        update_hashes(Path(sys.argv[2]).resolve())
    elif sys.argv[1] == "validate":
        validate_files(Path(sys.argv[2]).resolve())
    elif sys.argv[1] == "adjust":
        adjust_auxiliaries(Path(sys.argv[2]).resolve())
    else:
        raise SystemExit("Uso: reorganizar.py snapshot | migrate carpeta_auditoria")
