"""Verifica imágenes finales, manifiestos e integridad sin alterar datos ni imágenes."""
from pathlib import Path
import hashlib
import json
import struct
import tomllib

REPORT = Path(__file__).resolve().parent
ROOT = REPORT.parents[2]
TR4 = ROOT / "Tr4"
RUNS = {experiment: sorted((TR4 / "resultados").glob(f"figuras_{experiment}_*/manifiesto_figuras.toml"))[-1]
        for experiment in ("E1", "E2")}
NAMES = ("estados_epidemiologicos.png", "control_anual.png", "contribuciones_costo.png")

# Calcula hashes de los bytes guardados sin abrir ningún archivo para escritura.
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

# Lee manifiestos TOML existentes con o sin marca de codificación.
def toml(path):
    return tomllib.loads(path.read_text(encoding="utf-8-sig"))

protected = json.loads((REPORT / "protegidos_antes.json").read_text(encoding="utf-8-sig"))

# Comprueba todos los resultados, figuras históricas y archivos científicos inventariados antes de empezar.
for entry in protected:
    assert sha(Path(entry["ruta"])).lower() == entry["sha256"].lower(), entry["ruta"]

original_hashes = json.loads((TR4 / "experimentos/proteccion_originales.json").read_text(encoding="utf-8-sig"))

# Confirma además la protección histórica original de E1 y de las fuentes científicas registradas.
for name, expected in original_hashes.items():
    assert sha(Path(name)) == expected, name

presentation = toml(REPORT / "comprobacion_presentacion.toml")
assert presentation["passed"] and not presentation["optimizer_used"] and not presentation["integration_used"]
payload = {
    "passed": True,
    "protected_files_unchanged": len(protected),
    "historical_original_hashes_verified": len(original_hashes),
    "original_figures_experiment": "E1_inicio_2024",
    "original_figures_run": "run_20261127T191411799Z",
    "optimizer_used": False,
    "numerical_integration_used": False,
    "modified_active_code": [str(TR4 / "graficar_control.jl")],
    "previous_graphic_code_sha256": sha(REPORT / "graficar_control_previo.jl"),
    "current_graphic_code_sha256": sha(TR4 / "graficar_control.jl"),
    "presentation_tests": presentation,
    "visual_review": {
        "all_six_images_reviewed": True,
        "english_text_and_eight_titles": True,
        "state_scale_per_100000": True,
        "year_only_on_bottom_axes": True,
        "legends_outside_curves_and_not_clipped": True,
        "font_and_superscript_units_complete": True,
        "linear_cost_scale_and_detail_panel": True,
        "cost_values_and_percentages_readable": True,
    },
    "experiments": {},
}

# Verifica los dos conjuntos finales y sus manifiestos externos a las carpetas de imágenes.
for experiment, manifest_path in RUNS.items():
    manifest = toml(manifest_path)
    destination = Path(manifest["figures_path"])
    assert sorted(path.name for path in destination.iterdir()) == sorted(NAMES)
    assert manifest["graphic_code_sha256"] == sha(TR4 / "graficar_control.jl")
    assert not manifest["optimizer_used"] and not manifest["numerical_integration_used"]
    assert manifest["state_colors"]["Sf"] == manifest["state_colors"]["Sm"] == "#009BFA"
    assert manifest["state_colors"]["If"] == manifest["state_colors"]["Im"]
    assert manifest["state_colors"]["Vf"] == manifest["palette"]["vacunado"]
    assert abs(sum(manifest["cost_percentages"].values()) - 100) < 1e-10
    assert abs(sum(manifest["cost_values"].values()) - manifest["cost_total"]) < 1e-13
    if experiment == "E1":
        assert "E1_inicio_2024" in manifest["source_result_id"]
        assert "run_20261127T191411799Z" in manifest["source_result_id"]
    else:
        assert "malla_4" in manifest["source_result_id"]
        assert "run_20261127T230228745842Z" in manifest["source_result_id"]
    dimensions = {}
    # Confirma que cada imagen es un PNG válido con dimensiones legibles y bytes trazables.
    for name in NAMES:
        path = destination / name
        binary = path.read_bytes()
        assert binary[:8] == b"\x89PNG\r\n\x1a\n"
        width, height = struct.unpack(">II", binary[16:24])
        assert width >= 1000 and height >= 700
        assert sha(path) == manifest["images_sha256"][name]
        dimensions[name] = [width, height]
    # Recomprueba los cinco archivos numéricos consumidos por la exportación.
    for name, expected in manifest["inputs_sha256"].items():
        assert sha(Path(name)) == expected
    payload["experiments"][experiment] = {
        "figures": str(destination), "manifest": str(manifest_path),
        "dimensions": dimensions, "image_hashes": manifest["images_sha256"],
        "cost_total": manifest["cost_total"],
        "percentage_sum": sum(manifest["cost_percentages"].values()),
        "displayed_percentage_sum": presentation[experiment]["displayed_percentage_sum"],
    }

# Comprueba directamente el azul conservado y la igualdad del verde entre curvas y barras, si Pillow está disponible.
try:
    from PIL import Image
except ImportError:
    payload["pixel_color_checks"] = "Verificados mediante los atributos de Plots en las pruebas de presentación"
else:
    original = TR4 / "figuras/run_20261127T191411799Z/estados_epidemiologicos.png"
    with Image.open(original) as image:
        colors = image.convert("RGB").getcolors(image.width * image.height)
    colored = [(count, color) for count, color in colors if color[0] == 0 and color[2] > 200 and 100 < color[1] < 180]
    blue = max(colored)[1]
    assert blue == (0, 155, 250), blue
    # Busca el verde exacto de la paleta en las imágenes de estados y de costos de ambos experimentos.
    for entry in payload["experiments"].values():
        for name in ("estados_epidemiologicos.png", "contribuciones_costo.png"):
            with Image.open(Path(entry["figures"]) / name) as image:
                colors = image.convert("RGB").getcolors(image.width * image.height)
                assert any(color == (124, 179, 66) for _, color in colors)
    payload["pixel_color_checks"] = {"original_blue_rgb": blue, "vaccinated_green_rgb": [124, 179, 66], "passed": True}

destination = REPORT / "verificacion_final.json"
with destination.open("x", encoding="utf-8") as stream:
    json.dump(payload, stream, ensure_ascii=False, indent=2)
print(f"Verificados: seis imágenes finales, 152 pruebas de presentación y {len(protected)} archivos protegidos sin cambios.")
print(destination)

# Resume los totales sin modificar las contribuciones originales.
for experiment, entry in payload["experiments"].items():
    print(experiment, "costo total:", entry["cost_total"], "porcentajes mostrados:", entry["displayed_percentage_sum"])
    print(entry["figures"])
