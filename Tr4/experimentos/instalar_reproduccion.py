"""Añade lanzadores portables a las copias conservadas sin editar su código matemático."""
from pathlib import Path
import json
import hashlib
from preservar_experimentos import exact_copy, write_new_json

ROOT = Path(__file__).resolve().parent

# Representa valores simples con sintaxis compatible con TOML y conserva precisión numérica.
def atom(value):
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, str):
        return json.dumps(value, ensure_ascii=False)
    if isinstance(value, (int, float)):
        return repr(value)
    if isinstance(value, list):
        return "[" + ", ".join(atom(item) for item in value) + "]"
    raise TypeError(type(value))

# Serializa tablas anidadas de los perfiles; no recalcula ningún parámetro.
def dump_toml(table, prefix=()):
    lines = []
    if prefix:
        lines.append("[" + ".".join(atom(key) for key in prefix) + "]")
    # Escribe primero valores escalares y vectores de esta tabla.
    for key, value in table.items():
        if not isinstance(value, dict):
            lines.append(atom(key) + " = " + atom(value))
    # Recorre las subtablas manteniendo sus nombres y sus números originales.
    for key, value in table.items():
        if isinstance(value, dict):
            lines.append("")
            lines.append(dump_toml(value, prefix + (key,)))
    return "\n".join(lines) + "\n"

# Crea archivos auxiliares nuevos o verifica que una instalación previa sea idéntica.
def write_text(path, payload):
    if path.exists():
        assert path.read_text(encoding="utf-8-sig") == payload
    else:
        path.write_text(payload, encoding="utf-8")

# Instala únicamente adaptación de rutas y lanzamiento; los cinco módulos congelados se conservan.
def install(identifier):
    root = ROOT / "J1" / identifier
    profile = json.loads((root / "configuracion/perfil.json").read_text(encoding="utf-8-sig"))
    mapping = json.loads((root / "configuracion/rutas_fuentes.json").read_text(encoding="utf-8-sig"))
    write_text(root / "configuracion/perfil.toml", dump_toml(profile))
    write_text(root / "configuracion/rutas_fuentes.toml",
               dump_toml(dict(paths=list(mapping), copies=list(mapping.values()))))
    exact_copy(ROOT / "lanzador_experimento.jl", root / "codigo/lanzador_experimento.jl")
    shell = '''param([switch]$Ejecutar)
# Usa el entorno bloqueado y las copias locales de este experimento, sin actualizar paquetes.
$ErrorActionPreference = "Stop"
$experimentRoot = $PSScriptRoot
$mode = if ($Ejecutar) { "--ejecutar" } else { "--solo-validar" }
& julia "--project=$experimentRoot\\codigo" --startup-file=no "$experimentRoot\\codigo\\lanzador_experimento.jl" $experimentRoot $mode
exit $LASTEXITCODE
'''
    write_text(root / "reproducir.ps1", shell)
    entries = [p for sub in ("codigo", "configuracion") for p in (root / sub).rglob("*")
               if p.is_file() and p.name != "huellas_archivo.toml"]
    entries.append(root / "reproducir.ps1")
    entries.sort()
    paths = [p.relative_to(root).as_posix() for p in entries]
    hashes = [hashlib.sha256(p.read_bytes()).hexdigest() for p in entries]
    write_text(root / "configuracion/huellas_archivo.toml",
               dump_toml(dict(paths=paths, sha256=hashes)))
    write_new_json(root / "manifiesto_reproduccion.json",
        dict(experiment_id=identifier, archive_paths=paths, archive_sha256=hashes,
             code_source="E1: versión de cinco archivos verificada por manifiesto; E2: congelada antes de ejecutar",
             adapter_status="Lanzador añadido para portabilidad; no reescribe dinámica, costo ni restricciones",
             original_snapshot_unchanged=True,
             runtime_changes="Solo remapeo de rutas absolutas a las copias locales",
             validation_command=".\\reproducir.ps1",
             optimization_command=".\\reproducir.ps1 -Ejecutar",
             writes="Carpeta nueva resultados/run_UTC; nunca sobrescribe una ejecución previa",
             weights_note="Los pesos son exploratorios, no calibrados ni definitivos."))
    print("Reproducción independiente preparada:", root, flush=True)

# Prepara ambos perfiles; no ejecuta ningún optimizador.
if __name__ == "__main__":
    install("E1_inicio_2024")
    install("E2_inicio_2016")

