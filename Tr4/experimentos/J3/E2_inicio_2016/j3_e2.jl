module Tr4J3E2
using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, ForwardDiff, LinearAlgebra, SparseArrays, TOML, SHA, Dates, Test
const RAIZ_TR4 = normpath(joinpath(@__DIR__, "..", "..", ".."))
const RAIZ_CONFIG = joinpath(RAIZ_TR4, "configuracion_control", "J3")
const RAIZ_FIGURAS = joinpath(RAIZ_TR4, "figuras", "J3", "E2_inicio_2016")
const E1_J3 = joinpath(RAIZ_TR4, "experimentos", "J3", "E1_inicio_2024")
const E2_J2 = joinpath(RAIZ_TR4, "experimentos", "J2", "E2_inicio_2016")
const RESULTADOS_J2 = joinpath(E2_J2, "optimizacion", "resultados", "run_20261205T020547931Z")
# Carga funciones y constantes, nunca los lanzadores ni las auditorías históricas de otras etapas.
include(joinpath(E1_J3, "j3_e1.jl"))
include(joinpath(E2_J2, "j2_e2.jl"))
const J3E1, BASE = Tr4J3E1, Tr4J2E2
const FIJOS = BASE.CORE
const CD = OptimalControl.CTDirect
const NM = CD.NLPModels
const AD = Base.get_extension(CD, :CTDirectExtADNLP).ADNLPModels
const ANIOS = 2016:2040
const B3, PESOS = J3E1.B3, J3E1.PESOS
const TOL_CAPACIDAD, TOL_COSTO, TOL_ESTADO = J3E1.TOL_CAPACIDAD, J3E1.TOL_COSTO, J3E1.TOL_ESTADO
const OPCIONES = J3E1.OPCIONES
const COSTO_REFERENCIA_FACTIBLE = 10.897610173031676
const COSTO_J2_BENCHMARK = 10.640441572454986
const referencia_anual, tasa_aplicada = BASE.referencia_anual, BASE.tasa_aplicada
const escribir_csv, escribir_toml = BASE.escribir_csv, BASE.escribir_toml
const reutilizar_funciones = BASE.reutilizar_funciones
const errores_factibilidad = J3E1.errores_factibilidad
# El campo canónico se reutiliza literalmente; E2 siempre le entrega annual_year de forma explícita.
reutilizar_funciones(@__MODULE__, joinpath(RAIZ_CONFIG, "problema_optimo.jl"), (:dinamica_mayer_j3,))
reutilizar_funciones(@__MODULE__, joinpath(RAIZ_CONFIG, "discretizacion_optimizacion.jl"), (:paso_gl3_j3,))
reutilizar_funciones(@__MODULE__, joinpath(RAIZ_TR4, "configuracion_control", "J2", "discretizacion_optimizacion.jl"), (:resolver,))
reutilizar_funciones(@__MODULE__, joinpath(E1_J3, "j3_e1.jl"), (:diagnostico_j3!,))
reutilizar_funciones(@__MODULE__, joinpath(E1_J3, "resultados_y_optimizacion.jl"),
    (:guardar_candidato, :guardar_resultados))

# Conserva el mismo límite físico anual, ahora con las veinticinco filas demográficas de E2.
capacidad_anual(year, data) = referencia_anual(year, data).w

# Recupera los controles J2 como referencia científica; nunca se declaran factibles para J3.
function controles_j2()
    rows = split.(readlines(joinpath(RESULTADOS_J2, "control_anual.csv")), ',')
    index = findfirst(==("u_f"), first(rows))
    return BASE.validar_controles([parse(Float64, row[index]) for row in rows[2:end]])
end

# Integra desde las CI de 2016 usando el campo y los contadores canónicos de J3.
function simular(U, data; algoritmo=Vern9())
    values = BASE.validar_controles(U)
    cfg = BASE.Tr4Configuracion.ConfiguracionControl(año_inicio=2016)
    initial = BASE.Tr4Configuracion.estado_inicio(data, cfg)
    state, segments = vcat(initial, zeros(8)), Any[]
    # Los proveedores conservan el año izquierdo y todos los estados pasan al intervalo siguiente.
    for (i, year) in enumerate(ANIOS)
        par = (data=data, cfg=cfg, year=year, u=values[i])
        problem = ODEProblem(diagnostico_j3!, copy(state), (Float64(i - 1), Float64(i)), par)
        sol = solve(problem, algoritmo; OPCIONES..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló J3-E2 en $year")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=values, segmentos=segments, inicial=initial, final=state)
end

# Protege todos los archivos anteriores y permite adiciones únicamente en las dos rutas de J3-E2.
function verificar_preservacion()
    inventory = TOML.parsefile(joinpath(@__DIR__, "preservacion_inicial.toml"))
    changed, additions = String[], String[]
    known = Set(normpath.(inventory["paths"]))
    # Incluye J3-E1, J2 completo, J1, F1 y el entorno Julia original.
    for (path, expected) in zip(inventory["paths"], inventory["sha256"])
        (!isfile(path) || bytes2hex(sha256(read(path))) != expected) && push!(changed, path)
    end
    roots = (@__DIR__, RAIZ_FIGURAS)
    # Ningún archivo nuevo puede aparecer en la configuración canónica ni en otro experimento.
    for (folder, _, files) in walkdir(RAIZ_TR4)
        any(root -> first(splitpath(relpath(folder, root))) != "..", roots) && continue
        # Conserva los nombres y ubicaciones originales además de sus contenidos.
        for name in files
            path = normpath(joinpath(folder, name))
            path in known || push!(additions, path)
        end
    end
    return Dict("accepted" => isempty(changed) && isempty(additions), "checked_files" => length(known),
        "changed_or_missing" => changed, "added_outside_J3_E2" => additions)
end

include("transcripcion_e2.jl")
include("validacion_e2.jl")
include("resultados_y_optimizacion.jl")
include("figuras_e2.jl")
end
