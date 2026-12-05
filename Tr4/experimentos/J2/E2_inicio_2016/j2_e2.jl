module Tr4J2E2
using OrdinaryDiffEq, TOML, SHA, Dates, Test
const RAIZ_TR4 = normpath(joinpath(@__DIR__, "..", "..", ".."))
const E1 = joinpath(RAIZ_TR4, "experimentos", "J2", "E1_inicio_2024")
include(joinpath(E1, "j2_controles_fijos.jl"))
const CORE = Tr4J2E1
const Tr4F0F1 = CORE.Tr4F0F1
const Tr4Configuracion = CORE.Tr4Configuracion
const ANIOS = 2016:2040
const PESOS, B2, OPCIONES = CORE.PESOS, CORE.B2, CORE.OPCIONES
const escribir_csv, escribir_toml = CORE.escribir_csv, CORE.escribir_toml
const flujos_j2 = CORE.flujos_j2
const tasa_aplicada = CORE.tasa_aplicada
const referencia_anual = CORE.referencia_anual
const parametros_control = Tr4Configuracion.parametros_control
const tasas_control = Tr4Configuracion.tasas_control
include("reutilizacion.jl")

# Añade coberturas históricas a los datos compartidos sin alterar la instantánea F1.
struct DatosE2{T}
    base::T
    coberturas::Dict{Int,Dict{String,Float64}}
end

# Delega los parámetros físicos al proveedor original; solo añade la tabla nominal histórica.
function Base.getproperty(data::DatosE2, nombre::Symbol)
    nombre in (:base, :coberturas) && return getfield(data, nombre)
    return getproperty(getfield(data, :base), nombre)
end

# Lee las ocho coberturas de su CSV F1 protegido, incluido 0.9921 en 2017.
function cargar_f1()
    cfg = Tr4Configuracion.ConfiguracionControl(año_inicio=2016)
    base = Tr4Configuracion.cargar_datos(cfg)
    covers = Tr4Configuracion.Tr4DatosF1.cargar_coberturas(base)
    data = DatosE2(base, covers)
    Tr4Configuracion.estado_inicio(data, cfg) == data.raw["state_2016"] || error("CI de 2016 inconsistentes")
    covers[2017]["coverage_f"] == 0.9921 || error("Cambió la cobertura de 2017")
    return data
end

# Extiende por despacho la referencia original: historia F1 hasta 2023 y referencia E1 desde 2024.
function CORE.referencia_anual(year::Integer, data::DatosE2)
    year in ANIOS || throw(ArgumentError("J2-E2 admite 2016–2040"))
    year >= 2024 && return CORE.referencia_anual(year, data.base)
    c = data.coberturas[year]["coverage_f"]
    return Tr4Configuracion.Tr4DatosF1.referencia_cobertura(year,data,c)
end

# Exige veinticinco controles anuales sin añadir límites sobre cobertura o capacidad.
function validar_controles(U)
    length(U) == 25 || throw(DimensionMismatch("Se requieren 25 controles"))
    all(u -> u isa Real && isfinite(u) && -1 <= u <= 1, U) || throw(ArgumentError("Controles inválidos"))
    return Float64.(U)
end

# Reutiliza íntegramente las ocho ecuaciones y los ocho contadores validados de J2-E1.
function simular(U, data; algoritmo=Vern9(), opciones=OPCIONES)
    values = validar_controles(U)
    initial = Tr4Configuracion.estado_inicio(data, Tr4Configuracion.ConfiguracionControl(año_inicio=2016))
    state = vcat(initial, zeros(8))
    segments = Any[]
    # Conserva el proveedor izquierdo al cerrar cada año y arrastra estados y contadores completos.
    for (i, year) in enumerate(ANIOS)
        par = (data=data, year=year, u=values[i], k_f=tasa_aplicada(year, values[i], data),
            parametros=parametros_control(data; annual_year=year))
        problem = ODEProblem(CORE.dinamica_diagnostica!, copy(state),
            (Float64(year - 2016), Float64(year - 2015)), par)
        sol = solve(problem, algoritmo; opciones..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló la integración de $year")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=values, segmentos=segments, inicial=initial, final=state)
end

# Comprueba cada archivo previo y prohíbe adiciones fuera del experimento y sus figuras.
function verificar_preservacion()
    original = TOML.parsefile(joinpath(@__DIR__, "preservacion_inicial.toml"))
    changed, additions = String[], String[]
    known = Set(normpath.(original["paths"]))
    # Incluye todos los resultados de E1, J1, las configuraciones y el modelo original.
    for (path, expected) in zip(original["paths"], original["sha256"])
        (!isfile(path) || bytes2hex(sha256(read(path))) != expected) && push!(changed, path)
    end
    roots = (@__DIR__, joinpath(RAIZ_TR4, "figuras", "J2", "E2_inicio_2016"))
    # Solo permite archivos nuevos dentro de las dos ubicaciones autorizadas.
    for (folder, _, files) in walkdir(RAIZ_TR4)
        any(root -> first(splitpath(relpath(folder, root))) != "..", roots) && continue
        # Detecta adiciones a configuraciones compartidas o a experimentos anteriores.
        for name in files
            path = normpath(joinpath(folder, name))
            path in known || push!(additions, path)
        end
    end
    return Dict("accepted" => isempty(changed) && isempty(additions), "checked_files" => length(known),
        "changed_or_missing" => changed, "added_outside_E2" => additions)
end

include("validacion_e2.jl")
end
