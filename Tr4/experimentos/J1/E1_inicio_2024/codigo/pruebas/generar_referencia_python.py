"""Genera referencias evaluando el código Python real; no integra ni calibra."""
from __future__ import annotations
import argparse
from dataclasses import asdict, replace
import hashlib
import json
from pathlib import Path
import platform
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
DEFAULT_SOURCE = Path(__file__).resolve().parent / '../../../../Python_HPV'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def toml_value(value):
    if hasattr(value, "tolist"):
        value = value.tolist()
    return json.dumps(value, ensure_ascii=False, allow_nan=False)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--python-root", type=Path, default=DEFAULT_SOURCE)
    args = parser.parse_args()
    root = args.python_root.resolve()
    julia_root = HERE.parents[1]
    if not (root / "src/hpv/models/tr4/equations.py").is_file():
        raise FileNotFoundError(root)

    # Prohíbe mutaciones del proyecto Python y de los archivos Julia preexistentes.
    readonly_files = [
        julia_root / "ejemplos/goddard_directo.jl",
        julia_root / "ejemplos/goddard_indirecto.jl",
        julia_root / "Project.toml", julia_root / "Manifest.toml",
    ]
    def protected(path):
        if isinstance(path, (str, bytes)):
            path = Path(path.decode() if isinstance(path, bytes) else path).resolve()
            return path.is_relative_to(root) or path in readonly_files
        return False
    def guard(event, values):
        if event == "open" and protected(values[0]):
            mode, flags = values[1:3]
            import os
            if (isinstance(mode, str) and any(c in mode for c in "wax+")) or (
                isinstance(flags, int) and flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC)
            ):
                raise PermissionError("La referencia Python es de solo lectura")
        if event in ("os.remove", "os.rmdir", "os.mkdir", "os.rename"):
            if any(protected(v) for v in values[:2]):
                raise PermissionError("Mutación de una referencia protegida")
    sys.addaudithook(guard)

    source_files = [
        root / "src/hpv/models/tr4/equations.py",
        root / "src/hpv/models/demography.py",
        root / "src/hpv/models/tr4/parameters.py",
        root / "src/hpv/models/tr4/initial_conditions.py",
        root / "src/hpv/models/tr4/joint_temporal_calibration.py",
        root / "src/hpv/models/tr4/four_transmission_blocks_experiment_E.py",
        root / "src/hpv/calibrations/tr4/shared/families/f.py",
        root / "src/hpv/calibrations/tr4/selected/selected_simulation.py",
        root / "src/hpv/calibrations/tr4/selected/vaccination_formulations.py",
        root / "src/hpv/calibrations/tr4/selected/scientific_configuration.json",
        root / "src/hpv/utils/vaccination.py",
        root / "src/hpv/parameters/demography.py",
    ] + readonly_files
    before = {str(p): sha(p) for p in source_files}
    sys.path.insert(0, str(root / "src"))
    import numpy as np
    from hpv.models.tr4.equations import derivatives
    from hpv.calibrations.tr4.selected.selected_simulation import load_candidate

    candidates = {name: load_candidate(name, vaccination_formulation="weighted_coverage")
                  for name in ("F1", "G")}
    rate_names = tuple(asdict(candidates["F1"]["module"].parameter_at(
        0.0, candidates["F1"]["theta"], candidates["F1"]["inputs"])))
    output = [
        "schema_version = 1",
        'description = "Selectores F1/G; weighted_coverage; sin recalibraciones ni integración"',
        "python_version = " + toml_value(platform.python_version()),
        "numpy_version = " + toml_value(np.__version__),
        "rate_names = " + toml_value(rate_names),
        "comparison_rtol = 1e-12",
        "comparison_atol = 1e-14",
        "balance_atol = 1e-13",
    ]
    for name, candidate in candidates.items():
        output += ["", "[[configurations]]", "id = " + toml_value(name),
                   'mode = "constant_population_differentiated"',
                   'vaccination_formulation = "weighted_coverage"',
                   "source = " + toml_value(str(root / "src/hpv/calibrations/tr4/selected/scientific_configuration.json")),
                   "initial_state = " + toml_value(candidate["module"].initial_state(
                       candidate["theta"], candidate["inputs"].conditioning))]
        for table, data in (
            ("theta", dict(zip(candidate["module"].NAMES, candidate["theta"].tolist()))),
            ("conditioning", asdict(candidate["inputs"].conditioning)),
        ):
            output += ["[configurations." + table + "]"]
            output += [key + " = " + toml_value(value) for key, value in data.items()]
        for segment in candidate["inputs"].segments:
            output += ["[[configurations.segments]]",
                       "years = " + toml_value(segment.observations.years),
                       "demographic = " + toml_value(segment.demographic),
                       "k_f = " + toml_value(segment.k_f)]

    points = [(f"interior_{t}", t, None) for t in
              (0.0, 0.125, 0.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.0)]
    for year in range(2017, 2024):
        boundary = float(year - 2016)
        points += [
            (f"antes_{year}", boundary-1e-8, None),
            (f"derecha_{year}", boundary, None),
            (f"despues_{year}", boundary+1e-8, None),
            (f"cierre_{year-1}", boundary, year-1),
        ]
    points += [(f"prevfloat_{year}", float(np.nextafter(year-2016.0, -np.inf)), None)
               for year in (2019, 2020, 2022)]
    points += [("cierre_2023", 8.0, 2023)]
    count = 0
    for name, candidate in candidates.items():
        rng = np.random.default_rng(20261126)
        random_f, random_m = rng.random(6), rng.random(2)
        random_x = np.r_[random_f/random_f.sum(), random_m/random_m.sum()]
        initial = candidate["module"].initial_state(candidate["theta"], candidate["inputs"].conditioning)
        states = [
            ("inicial_propia", initial),
            ("interior_normalizado", np.array([.60, .25, .08, .04, .02, .01, .80, .20])),
            ("aleatorio_normalizado", random_x),
        ]
        for point_name, t, annual_year in points:
            q = candidate["module"].parameter_at(t, candidate["theta"], candidate["inputs"],
                                                annual_year=annual_year)
            for state_name, x in states:
                assert (x >= 0).all() and np.allclose([x[:6].sum(), x[6:].sum()], 1.0)
                for control_name, u in (("nulo", 0.0), ("constante_positivo", .25),
                                        ("historico", q.k_f)):
                    count += 1
                    dx = derivatives(x, replace(q, k_f=u),
                                     demography_mode="constant_population_differentiated")
                    dx0 = derivatives(x, replace(q, k_f=0.0),
                                      demography_mode="constant_population_differentiated")
                    fields = dict(id=count, configuration=name, point=point_name,
                                  t=t, annual_year=-1 if annual_year is None else annual_year,
                                  state_name=state_name, normalized=True, x=x, control_name=control_name,
                                  u=u, historical_k_f=q.k_f,
                                  rates=[getattr(q, k) for k in rate_names], expected=dx, expected_F0=dx0)
                    output += ["", "[[cases]]"]
                    output += [k + " = " + toml_value(v) for k, v in fields.items()]

        # Rama numérica max(N,eps): cero, debajo y encima del umbral.
        eps = np.finfo(float).eps
        edge_states = [
            ("ambos_totales_cero", np.zeros(8)),
            ("total_femenino_cero", np.r_[np.zeros(6), .8, .2]),
            ("total_masculino_cero", np.r_[np.full(6, 1/6), 0., 0.]),
            ("totales_bajo_eps", np.r_[np.full(6, eps/12), eps/8, eps/8]),
            ("totales_sobre_eps", np.r_[np.full(6, eps/3), eps, eps]),
        ]
        for state_name, x in edge_states:
            for t in (.5, 6.0):
                q = candidate["module"].parameter_at(t, candidate["theta"], candidate["inputs"])
                for control_name, u in (("nulo", 0.0), ("constante_positivo", .25), ("historico", q.k_f)):
                    count += 1
                    fields = dict(id=count, configuration=name, point="proteccion_denominadores",
                                  t=t, annual_year=-1, state_name=state_name, normalized=False, x=x,
                                  control_name=control_name, u=u, historical_k_f=q.k_f,
                                  rates=[getattr(q,k) for k in rate_names],
                                  expected=derivatives(x,replace(q,k_f=u),demography_mode="constant_population_differentiated"),
                                  expected_F0=derivatives(x,replace(q,k_f=0.),demography_mode="constant_population_differentiated"))
                    output += ["", "[[cases]]"]
                    output += [k + " = " + toml_value(v) for k,v in fields.items()]
    after = {str(p): sha(p) for p in source_files}
    if before != after:
        raise RuntimeError("Una referencia protegida cambió durante la exportación")
    output += ["", "[provenance]", "paths = " + toml_value(list(before)),
               "sha256 = " + toml_value(list(before.values())),
               "source_files_unchanged = true", "case_count = " + str(count)]
    (HERE / "referencia_python.toml").write_text("\n".join(output)+"\n", encoding="utf-8")
    print(json.dumps(dict(cases=count, configurations=list(candidates),
                          python=platform.python_version(), numpy=np.__version__,
                          source_files_unchanged=True), ensure_ascii=True))

if __name__ == "__main__":
    main()

