"""Verifica preservacion y alcance de la etapa 2 sin ejecutar el modelo ni optimizadores."""
from pathlib import Path
import difflib
import hashlib
import json
import re
import sys
import tomllib


# Calcula la huella binaria del archivo existente.
def huella(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


# Ignora solo lineas vacias para comparar el resto del codigo literalmente.
def lineas(text):
    return [line for line in text.splitlines() if line.strip()]


# Enmascara exclusivamente funciones de datos cuya equivalencia se verifica en Julia.
def enmascarar(text, names):
    # Recorre funciones superiores completas, sin modificar ninguna otra expresion.
    for name in names:
        pattern = r'(?ms)^function ' + re.escape(name) + r'\([^\n]*\).*?^end[ \t]*$'
        text, count = re.subn(pattern, '<PROVEEDOR:' + name + '>', text)
        assert count == 1, (name, count)
    return text


# Comprueba que no cambiaron configuraciones, formulaciones, controles ni convenciones particulares.
def revisar_adaptador(relative, before, after):
    if relative.endswith('J1/configuracion_control.jl') or relative.endswith('J2/datos_f1.jl'):
        functions = ['leer_historia', 'verificar_fuentes', 'cargar_datos', 'indice_anual',
                     'tasas_control', 'parametros_control', 'estado_inicio']
        old_loader = re.search(r'(?ms)^function cargar_datos\([^\n]*\).*?^end[ \t]*$', before).group()
        new_loader = re.search(r'(?ms)^function cargar_datos\([^\n]*\).*?^end[ \t]*$', after).group()
        assert lineas(old_loader.split('    raw = TOML.parsefile(cfg.instantanea)')[0]) == \
            lineas(new_loader.split('    return Tr4DatosF1.cargar_datos(cfg, Tr4F0F1)')[0])
        before, after = enmascarar(before, functions), enmascarar(after, functions)
        loader = '# Carga el proveedor comun sin importar decisiones de otro problema.\ninclude(joinpath(@__DIR__, "..", "..", "src", "datos", "f1.jl"))\n'
        assert after.count(loader) == 1
        after = after.replace(loader, '')
        short = r'(?m)^(?:años_control|a_namedtuple|cobertura_a_tasa|tasa_a_cobertura)\([^\n]*\) = [^\n]+$'
        before, after = re.sub(short, '<ADAPTADOR>', before), re.sub(short, '<ADAPTADOR>', after)
    elif relative.endswith('J2/configuracion_control.jl'):
        before, after = enmascarar(before, ['referencia_anual']), enmascarar(after, ['referencia_anual'])
    else:
        # Verifica tambien los contratos propios de E2 dentro de las dos funciones adaptadas.
        required = ['year in ANIOS || throw(ArgumentError("J2-E2 admite 2016–2040"))',
                    'year >= 2024 && return CORE.referencia_anual(year, data.base)',
                    'c = data.coberturas[year]["coverage_f"]',
                    'Tr4Configuracion.estado_inicio(data, cfg) == data.raw["state_2016"] || error("CI de 2016 inconsistentes")',
                    'covers[2017]["coverage_f"] == 0.9921 || error("Cambió la cobertura de 2017")']
        # Conserva la seleccion de referencias y las comprobaciones de CI y cobertura historica.
        for expression in required:
            assert expression in before and expression in after, expression
        names = ['cargar_f1', 'CORE.referencia_anual']
        before, after = enmascarar(before, names), enmascarar(after, names)
    assert lineas(before) == lineas(after), relative
    return True


# Contrasta el inventario previo, las pruebas exactas y los cambios permitidos, conservando evidencia.
def main():
    assert len(sys.argv) == 2, 'Uso: verificar_datos_f1.py carpeta_de_auditoria'
    audit = Path(sys.argv[1]).resolve()
    baseline = json.loads((audit / 'preservacion_antes.json').read_text(encoding='utf-8'))
    root = Path(baseline['root'])
    assert audit.is_relative_to(root / 'Tr4/pruebas/salidas_datos_f1')
    output = audit / 'preservacion_despues.json'
    assert not output.exists(), output
    allowed = {str((root / relative).resolve()) for relative in baseline['allowed_changes']}
    changed, missing, figures, unchanged_figures = [], [], 0, 0
    # Verifica cada archivo anterior, incluidas las figuras y pruebas aceptadas de la etapa 1.
    for name, expected in baseline['sha256'].items():
        path = Path(name)
        if not path.is_file():
            missing.append(name)
            continue
        same = huella(path) == expected
        if not same:
            changed.append(name)
        if path.suffix.lower() in ('.png', '.pdf'):
            figures += 1
            unchanged_figures += same
    assert not missing, missing
    assert set(changed) == allowed, changed
    assert figures == unchanged_figures == baseline['historical_figures']
    patch, adapter_checks = [], {}
    # Confirma la conservacion de las copias anteriores y limita los cambios a los adaptadores de datos.
    for relative in baseline['allowed_changes']:
        previous = audit / 'originales' / relative
        assert huella(previous) == baseline['sha256'][str((root / relative).resolve())]
        before = previous.read_text(encoding='utf-8-sig')
        after = (root / relative).read_text(encoding='utf-8-sig')
        adapter_checks[relative] = revisar_adaptador(relative, before, after)
        patch.extend(difflib.unified_diff(before.splitlines(True), after.splitlines(True),
                                        fromfile='a/' + relative, tofile='b/' + relative))
    new_sources = ['Tr4/src/datos/f1.jl', 'Tr4/pruebas/datos_f1_comun.jl', 'Tr4/pruebas/verificar_datos_f1.py']
    # Incorpora los archivos nuevos al parche de revision y registra sus huellas actuales.
    for relative in new_sources:
        text = (root / relative).read_text(encoding='utf-8-sig')
        patch.extend(difflib.unified_diff([], text.splitlines(True), fromfile='/dev/null', tofile='b/' + relative))
    provider = (root / new_sources[0]).read_text(encoding='utf-8')
    assert 'Meta.parseall' not in provider and 'Core.eval' not in provider
    assert 'experimentos' not in provider and 'include(' not in provider
    additions = []
    # Rechaza escrituras nuevas fuera del proveedor, sus pruebas y la carpeta propia de evidencias.
    for path in (root / 'Tr4').rglob('*'):
        if path.is_file() and str(path.resolve()) not in baseline['sha256']:
            relative = path.relative_to(root).as_posix()
            assert path.resolve().is_relative_to(audit) or relative in new_sources, relative
            additions.append(relative)
    prior = tomllib.loads((audit / 'equivalencia_previa.toml').read_text(encoding='utf-8'))
    post = tomllib.loads((audit / 'equivalencia_posterior_final.toml').read_text(encoding='utf-8'))
    assert prior['accepted'] and post['accepted']
    assert not prior['optimizer_used'] and not post['optimizer_used'] and not post['ode_used']
    expected_cases = ['J1_E1', 'J1_E2', 'J2_E1', 'J2_E2', 'J3_E1', 'J3_E2']
    assert prior['cases'] == post['cases'] == expected_cases
    assert prior['observations_sha256'] == post['observations_sha256'] == huella(audit / 'observaciones_originales.toml')
    key_files = {}
    # Comprueba explicitamente principal, ecuaciones, entorno y exportador aceptado de la etapa 1.
    for relative in ('Tr4/tr4_control_directo.jl', 'Tr4/f0_f1.jl', 'Project.toml', 'Manifest.toml',
                     'Tr4/src/salida/figuras.jl', 'Tr4/configuracion_control/J1/datos_f1.toml',
                     'Tr4/configuracion_control/J2/datos_f1.toml'):
        path = (root / relative).resolve()
        key_files[relative] = huella(path) == baseline['sha256'][str(path)]
    assert all(key_files.values())
    paths = root / 'Tr4/configuracion_control'
    assert (paths / 'J1/datos_f1.toml').read_bytes() == (paths / 'J2/datos_f1.toml').read_bytes()
    report = {'accepted': True, 'optimizer_used': False, 'ode_used': False,
              'protected_files': len(baseline['sha256']), 'unchanged_files': len(baseline['sha256']) - len(changed),
              'authorized_modified_files': changed, 'missing_files': missing,
              'historical_figures': figures, 'historical_figures_unchanged': unchanged_figures,
              'protected_key_files': key_files, 'adapter_scope_checks': adapter_checks,
              'original_providers_preserved': True, 'previous_tests': prior['test_counts'],
              'post_tests': post['test_counts'], 'cases': expected_cases,
              'observations_sha256': post['observations_sha256'],
              'new_source_sha256': {relative: huella(root / relative) for relative in new_sources},
              'new_files': additions,
              'pending': ['Las rutas e instantaneas compatibles permanecen; no se eliminan copias historicas',
                          'La captura transitiva de fuentes de futuras ejecuciones necesita una etapa propia',
                          'No se migran flujos, objetivos, NLP ni reutilizaciones numericas por analisis sintactico']}
    with (audit / 'cambios_etapa2.patch').open('x', encoding='utf-8', newline='\n') as stream:
        stream.writelines(patch)
    output.write_text(json.dumps(report, ensure_ascii=True, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({'accepted': True, 'protected': len(baseline['sha256']),
                      'historical_figures_unchanged': unchanged_figures, 'report': str(output)}))


if __name__ == '__main__':
    main()
