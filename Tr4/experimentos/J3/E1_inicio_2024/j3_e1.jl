module Tr4J3E1
using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, ForwardDiff, LinearAlgebra, SparseArrays, TOML, SHA, Dates, Test
const RAIZ_TR4 = normpath(joinpath(@__DIR__, "..", "..", ".."))
const RAIZ_CONFIG = joinpath(RAIZ_TR4, "configuracion_control", "J3")
const RAIZ_FIGURAS = joinpath(RAIZ_TR4, "figuras", "J3", "E1_inicio_2024")
const E1_J2 = joinpath(RAIZ_TR4, "experimentos", "J2", "E1_inicio_2024")
const RESULTADOS_J2 = joinpath(E1_J2, "optimizacion", "resultados", "run_20261205T013858471Z")
# Carga solo las funciones de J2; nunca ejecuta sus lanzadores ni sus auditorías de etapas anteriores.
include(joinpath(E1_J2, "optimizacion", "optimizacion_j2.jl"))
const J2 = OptimizacionJ2E1
const FIJOS = J2.FIJOS
const CD = OptimalControl.CTDirect
const NM = CD.NLPModels
const AD = Base.get_extension(CD, :CTDirectExtADNLP).ADNLPModels
const escribir_csv, escribir_toml = FIJOS.escribir_csv, FIJOS.escribir_toml
include(joinpath(RAIZ_TR4, "experimentos", "J2", "E2_inicio_2016", "reutilizacion.jl"))
include(joinpath(RAIZ_CONFIG, "configuracion_control.jl"))
include(joinpath(RAIZ_CONFIG, "problema_optimo.jl"))

# Adapta el orden de contadores diagnósticos al campo Mayer de J3, sin saturar ni reiniciar Q_vac.
function diagnostico_j3!(dy, y, par, t)
    mayer = dinamica_mayer_j3(t, vcat(y[1:8], y[16], y[14]), par.u, par.data, par.cfg; annual_year=par.year)
    flows = FIJOS.flujos_j2(t, y[1:8], par.u, par.year, par.data)
    dy[1:8] .= mayer[1:8]
    dy[9:13] .= flows.epidemiologicos
    dy[14], dy[15], dy[16] = mayer[10], flows.penalizacion, mayer[9]
    return nothing
end

# Integra el nuevo campo manteniendo la interfaz de los contadores validados de J2.
function simular(U, data; algoritmo=Vern9())
    values = FIJOS.validar_controles(U)
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl()
    initial = copy(data.raw["state_2024"])
    state, segments = vcat(initial, zeros(8)), Any[]
    # Arrastra los ocho estados y todos los contadores a través de las dieciséis fronteras interiores.
    for (i, year) in enumerate(ANIOS)
        par = (data=data, cfg=cfg, year=year, u=values[i])
        problem = ODEProblem(diagnostico_j3!, copy(state), (Float64(year - 2016), Float64(year - 2015)), par)
        sol = solve(problem, algoritmo; OPCIONES..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló J3 en $year")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=values, segmentos=segments, inicial=initial, final=state)
end

# Comprueba las fuentes previas y detecta cualquier archivo nuevo fuera de J3-E1 y su configuración.
function verificar_preservacion()
    inventory = TOML.parsefile(joinpath(@__DIR__, "preservacion_inicial.toml"))
    changed, additions = String[], String[]
    known = Set(normpath.(inventory["paths"]))
    # Protege también las fuentes externas F1, los proyectos Julia y todos los resultados anteriores.
    for (path, expected) in zip(inventory["paths"], inventory["sha256"])
        (!isfile(path) || bytes2hex(sha256(read(path))) != expected) && push!(changed, path)
    end
    roots = (@__DIR__, RAIZ_CONFIG, RAIZ_FIGURAS)
    # J3-E2 no es una ruta autorizada en esta etapa.
    for (folder, _, files) in walkdir(RAIZ_TR4)
        any(root -> first(splitpath(relpath(folder, root))) != "..", roots) && continue
        # Conserva las ubicaciones originales además de sus contenidos.
        for name in files
            path = normpath(joinpath(folder, name))
            path in known || push!(additions, path)
        end
    end
    return Dict("accepted" => isempty(changed) && isempty(additions), "checked_files" => length(known),
        "changed_or_missing" => changed, "added_outside_J3_E1" => additions)
end

include(joinpath(RAIZ_CONFIG, "discretizacion_optimizacion.jl"))
include("validacion.jl")
include("resultados_y_optimizacion.jl")
include("figuras.jl")
end
