"""Verifica preservacion, diferencias autorizadas e integridad PNG/PDF sin dependencias nuevas."""
from pathlib import Path
import hashlib
import json
import re
import struct
import sys
import tomllib
import zlib


# Calcula la huella de los bytes existentes sin modificar el archivo.
def huella(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


# Comprueba CRC, estructura, dimensiones y contenido raster de un PNG de Plots/GR.
def revisar_png(path):
    data = path.read_bytes()
    assert data[:8] == b'\x89PNG\r\n\x1a\n', path
    offset, compressed, palette = 8, bytearray(), b''
    width = height = depth = color = interlace = None
    ended = False
    # Recorre los bloques PNG y verifica su integridad, incluyendo los datos comprimidos.
    while offset < len(data):
        length = struct.unpack('>I', data[offset:offset + 4])[0]
        kind = data[offset + 4:offset + 8]
        payload = data[offset + 8:offset + 8 + length]
        crc = struct.unpack('>I', data[offset + 8 + length:offset + 12 + length])[0]
        assert zlib.crc32(kind + payload) & 0xffffffff == crc, path
        offset += length + 12
        if kind == b'IHDR':
            width, height, depth, color, compression, filtering, interlace = struct.unpack('>IIBBBBB', payload)
            assert compression == filtering == interlace == 0, path
        elif kind == b'PLTE':
            palette = payload
        elif kind == b'IDAT':
            compressed.extend(payload)
        elif kind == b'IEND':
            ended = True
            break
    assert ended and offset == len(data) and width > 0 and height > 0, path
    channels = {0: 1, 2: 3, 3: 1, 4: 2, 6: 4}[color]
    assert depth == 8, (path, depth)
    stride = width * channels
    raw = zlib.decompress(compressed)
    assert len(raw) == height * (stride + 1), path
    pixels, previous = bytearray(), bytearray(stride)
    # Reconstruye filtros PNG para comparar contenido, independientemente de la compresion del archivo.
    for row_index in range(height):
        start = row_index * (stride + 1)
        mode = raw[start]
        row = bytearray(raw[start + 1:start + stride + 1])
        assert mode in range(5), path
        # Recupera cada muestra usando los vecinos definidos por la especificacion PNG.
        for index in range(stride):
            left = row[index - channels] if index >= channels else 0
            above = previous[index]
            diagonal = previous[index - channels] if index >= channels else 0
            if mode == 1:
                predictor = left
            elif mode == 2:
                predictor = above
            elif mode == 3:
                predictor = (left + above) // 2
            elif mode == 4:
                estimate = left + above - diagonal
                distances = (abs(estimate - left), abs(estimate - above), abs(estimate - diagonal))
                predictor = (left, above, diagonal)[distances.index(min(distances))]
            else:
                predictor = 0
            row[index] = (row[index] + predictor) & 255
        pixels.extend(row)
        previous = row
    assert len(set(pixels)) > 2, ('Imagen vacia', path)
    return {'width': width, 'height': height, 'depth': depth, 'color_type': color,
            'pixel_sha256': hashlib.sha256(pixels + palette).hexdigest(), 'bytes': len(data)}


# Comprueba cabecera, paginas, dimensiones y tabla de referencias del PDF generado por GR.
def revisar_pdf(path):
    data = path.read_bytes()
    assert data.startswith(b'%PDF-') and data.rstrip().endswith(b'%%EOF'), path
    pages = len(re.findall(rb'/Type\s*/Page\b', data))
    boxes = re.findall(rb'/MediaBox\s*\[([^\]]+)\]', data)
    assert pages >= 1 and boxes and b'stream' in data and len(data) > 100, path
    dimensions = [list(map(float, box.split())) for box in boxes]
    assert all(box[2] > box[0] and box[3] > box[1] for box in dimensions), path
    reference = re.search(rb'startxref\s+(\d+)\s+%%EOF\s*$', data)
    assert reference, path
    position = int(reference.group(1))
    assert 0 < position < len(data) and data[position:position + 4] == b'xref', path
    return {'pages': pages, 'media_boxes': dimensions, 'bytes': len(data)}


# Descarta solo lineas vacias al comparar codigo; conserva texto, expresiones y comentarios restantes.
def lineas(text):
    return [line for line in text.splitlines() if line.strip()]


# Demuestra que los seis adaptadores solo cambiaron en las conexiones de exportacion autorizadas.
def revisar_adaptadores(root, audit, allowed):
    loader = re.compile(r'(?m)^# (?:Importa|Carga) .+\ninclude\(joinpath\(@__DIR__,[^\n]+"figuras.jl"\)\)\nusing \.Tr4ExportacionFiguras: guardar_figura\n')
    original_exporter = re.compile(r'(?ms)^# Guarda cada figura en PNG y PDF[^\n]+\nfunction guardar_figura\(fig, folder, name, paths\).*?^end\n')
    result = {}
    # Comprueba el contenido completo de cada adaptador, no solo el numero de lineas modificadas.
    for relative in allowed:
        before = (audit / 'originales' / relative).read_text(encoding='utf-8-sig')
        after = (root / relative).read_text(encoding='utf-8-sig')
        if relative.endswith('/j3_e2.jl'):
            before = before.replace('const guardar_figura = J3E1.guardar_figura\n', '')
        else:
            after, count = loader.subn('', after)
            assert count == 1, relative
            if '/J2/' in relative:
                before, count = original_exporter.subn('', before)
                assert count == 1, relative
            elif relative.endswith('/graficar_control.jl'):
                before = before.replace('Plots.savefig(p,joinpath(destination,name))',
                    'guardar_figura(p,destination,splitext(name)[1];formatos=("png",))')
            elif '/J3/E1_' in relative:
                before = before.replace('reutilizar_funciones(@__MODULE__, joinpath(E1_J2, "optimizacion", "figuras_j2.jl"), (:guardar_figura,))\n', '')
        assert lineas(before) == lineas(after), relative
        result[relative] = True
    return result


# Verifica todos los archivos protegidos y las salidas de prueba, guardando evidencia nueva.
def main():
    assert len(sys.argv) == 2, 'Uso: verificar_exportacion_figuras.py carpeta_de_preservacion'
    audit = Path(sys.argv[1]).resolve()
    baseline = json.loads((audit / 'preservacion_antes.json').read_text(encoding='utf-8'))
    root = Path(baseline['root'])
    assert audit.is_relative_to(root / 'Tr4/pruebas/salidas_exportacion')
    allowed = {str((root / path).resolve()) for path in baseline['allowed_changes']}
    changed, missing, historical, historical_unchanged = [], [], 0, 0
    # Contrasta huellas de todo el inventario previo, incluidas imagenes, datos, codigo y entorno.
    for name, expected in baseline['sha256'].items():
        path = Path(name)
        if not path.is_file():
            missing.append(name)
            continue
        same = huella(path) == expected
        if not same:
            changed.append(name)
        if path.suffix.lower() in ('.png', '.pdf'):
            historical += 1
            historical_unchanged += same
    assert not missing, missing
    assert set(changed) == allowed, changed
    assert historical == historical_unchanged == baseline['historical_figures']
    adapters = revisar_adaptadores(root, audit, baseline['allowed_changes'])
    additions = []
    permitted = {'Tr4/src/salida/figuras.jl', 'Tr4/pruebas/exportacion_figuras.jl',
                 'Tr4/pruebas/verificar_exportacion_figuras.py'}
    # Rechaza cualquier archivo nuevo fuera de la utilidad, sus pruebas y esta carpeta de evidencias.
    for path in (root / 'Tr4').rglob('*'):
        if path.is_file() and str(path.resolve()) not in baseline['sha256']:
            relative = path.relative_to(root).as_posix()
            assert path.resolve().is_relative_to(audit) or relative in permitted, relative
            additions.append(relative)
    julia = tomllib.loads((audit / 'informe_julia_aceptado.toml').read_text(encoding='utf-8'))
    assert julia['accepted'] and not julia['optimizer_used'] and not julia['ode_used']
    images = {}
    # Valida las rutas realmente devueltas y el contenido de cada archivo exportado.
    for name in julia['generated_paths']:
        path = Path(name)
        assert path.is_absolute() and path.resolve().is_relative_to(audit)
        images[name] = revisar_png(path) if path.suffix == '.png' else revisar_pdf(path)
    comparisons = {}
    # Compara pixeles PNG y dimensiones/paginas PDF de los exportadores anterior y compartido.
    for pair in julia['comparisons']:
        old_png, old_pdf = [images[name] for name in pair['previous']]
        new_png, new_pdf = [images[name] for name in pair['current']]
        assert old_png['pixel_sha256'] == new_png['pixel_sha256'], pair['name']
        assert (old_png['width'], old_png['height']) == (new_png['width'], new_png['height'])
        assert old_pdf['pages'] == new_pdf['pages'] and old_pdf['media_boxes'] == new_pdf['media_boxes']
        comparisons[pair['name']] = {'same_pixels': True, 'same_dimensions': True, 'same_pdf_pages': True}
    report = {'accepted': True, 'optimizer_used': False, 'protected_files': len(baseline['sha256']),
              'unchanged_protected_files': len(baseline['sha256']) - len(changed),
              'authorized_modified_files': changed, 'missing_files': missing,
              'historical_figures': historical, 'historical_figures_unchanged': historical_unchanged,
              'plotting_and_scientific_code_preserved': adapters, 'generated_files': images,
              'comparisons': comparisons, 'new_files': additions,
              'pending_scales': ['J2-E1/J2-E2: epidemiological_states normalized populations',
                                 'Historical J1 launch/comparison/mesh tools: normalized populations and Spanish labels'],
              'J1_formats_preserved': ['png'], 'J2_J3_formats_preserved': ['png', 'pdf']}
    destination = audit / 'preservacion_despues.json'
    assert not destination.exists(), destination
    destination.write_text(json.dumps(report, ensure_ascii=True, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'accepted': True, 'protected': len(baseline['sha256']),
                      'historical_figures_unchanged': historical_unchanged,
                      'generated_files': len(images), 'report': str(destination)}))


if __name__ == '__main__':
    main()
