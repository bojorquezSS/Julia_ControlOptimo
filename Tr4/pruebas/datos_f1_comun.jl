# Compara datos, fronteras, campos y flujos sin integrar ni ejecutar optimizadores.
using Test, TOML, SHA, ForwardDiff

const RAIZ_F1 = normpath(joinpath(@__DIR__, "..", ".."))
length(ARGS) == 2 || error("Uso: datos_f1_comun.jl previa|posterior carpeta_de_auditoria")
const FASE_F1, AUDITORIA_F1 = ARGS[1], abspath(ARGS[2])
FASE_F1 in ("previa", "posterior") || error("Fase desconocida")
startswith(relpath(AUDITORIA_F1, joinpath(@__DIR__, "salidas_datos_f1")), "..") && error("Ruta de auditoria invalida")
isfile(joinpath(AUDITORIA_F1, "preservacion_antes.json")) || error("Falta la preservacion previa")
const ARCHIVO_OBSERVACIONES = joinpath(AUDITORIA_F1, "observaciones_originales.toml")
const INFORME_F1 = joinpath(AUDITORIA_F1,
    FASE_F1 == "previa" ? "equivalencia_previa.toml" : "equivalencia_posterior_final.toml")
ispath(INFORME_F1) && error("No se sobrescriben informes")
FASE_F1 == "previa" && ispath(ARCHIVO_OBSERVACIONES) && error("La referencia original ya existe")
if FASE_F1 == "posterior"
    TOML.parsefile(joinpath(AUDITORIA_F1, "equivalencia_previa.toml"))["accepted"] || error("Falta equivalencia previa")
end
include(joinpath(RAIZ_F1, "Tr4", "src", "datos", "f1.jl"))

# Carga los consumidores reales como bibliotecas; sus funciones de ejecucion no se invocan.
for relative in ("Tr4/tr4_control_directo.jl",
        "Tr4/experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl",
        "Tr4/experimentos/J2/E2_inicio_2016/optimizacion_e2.jl",
        "Tr4/experimentos/J3/E1_inicio_2024/j3_e1.jl",
        "Tr4/experimentos/J3/E2_inicio_2016/j3_e2.jl")
    println("Cargando sin ejecutar: ", relative)
    flush(stdout)
    include(joinpath(RAIZ_F1, relative))
end

# Normaliza exclusivamente contenedores para registrar los valores exactos en TOML.
function para_toml(value)
    if value isa NamedTuple || value isa AbstractDict
        # Mantiene nombres y valores; solo convierte las claves en cadenas TOML.
        return Dict(string(k) => para_toml(v) for (k, v) in pairs(value))
    elseif value isa Tuple || value isa AbstractArray
        # Conserva el orden de los elementos sin redondear flotantes.
        return [para_toml(v) for v in value]
    elseif value isa Symbol
        return String(value)
    end
    return value
end

# Calcula una firma estable de tablas sin depender del orden de insercion de sus diccionarios.
function firma_tablas(value)
    buffer = IOBuffer()
    TOML.print(buffer, para_toml(value); sorted=true)
    return bytes2hex(sha256(take!(buffer)))
end

# Lee el vector aceptado del caso sin modificar sus tablas ni resolver el problema.
function controles_guardados(j, e)
    root = joinpath(RAIZ_F1, "Tr4", "experimentos", "J" * string(j), e == 1 ? "E1_inicio_2024" : "E2_inicio_2016")
    folder = if j == 1
        e == 1 ? joinpath(root, "resultados", "run_20261127T191411799Z") :
            joinpath(root, "refinamientos", "malla_4", "run_20261127T230228745842Z", "resultados")
    elseif j == 2
        joinpath(root, "optimizacion", "resultados", e == 1 ? "run_20261205T013858471Z" : "run_20261205T020547931Z")
    else
        joinpath(root, "resultados", e == 1 ? "run_20261205T025325007Z" : "run_20261205T034042977Z")
    end
    validation = TOML.parsefile(joinpath(folder, "validacion.toml"))
    @test validation["accepted"]
    name = j == 3 ? "control_y_capacidad_anual.csv" : "control_anual.csv"
    lines = readlines(joinpath(folder, name))
    column = findfirst(==(j == 1 ? "u" : "u_f"), split(first(lines), ','))
    # Conserva todos los digitos del control aceptado.
    controls = [parse(Float64, split(line, ',')[column]) for line in lines[2:end] if !isempty(line)]
    return controls, folder
end

# Selecciona el adaptador existente de cada caso, sin introducir otra politica cientifica.
function consumidor(j, e)
    j == 1 && return Tr4ControlDirecto
    j == 2 && return e == 1 ? OptimizacionJ2E1.FIJOS : OptimizacionJ2E2.FIJOS
    return e == 1 ? Tr4J3E1.FIJOS : Tr4J3E2.BASE
end

# Evalua la funcion Mayer original del caso en puntos interiores con su configuracion real.
function mayer_caso(j, e, t, x, u, data, cfg, year)
    j == 1 && return Tr4ControlDirecto.dinamica_mayer(t, vcat(x, 0.0), u, data, cfg; annual_year=year)
    if j == 2
        return e == 1 ? OptimizacionJ2E1.dinamica_mayer(t, vcat(x, 0.0), u, data, cfg) :
            OptimizacionJ2E2.dinamica_e2(t, vcat(x, 0.0), u, data)
    end
    problem = e == 1 ? Tr4J3E1 : Tr4J3E2
    return problem.dinamica_mayer_j3(t, vcat(x, 0.0, 0.0), u, data, cfg; annual_year=year)
end

# Compara todo el calendario F1, las referencias y la fisica de un caso contra el modulo comun.
function observar_caso(j, e)
    name = "J$(j)_E$(e)"
    println("Comparando ", name, ": todos los años y fronteras")
    flush(stdout)
    M = consumidor(j, e)
    C, P = M.Tr4Configuracion, M.Tr4F0F1
    cfg = C.ConfiguracionControl(año_inicio=e == 1 ? 2024 : 2016)
    data = j == 1 ? C.cargar_datos(cfg) : M.cargar_f1()
    shared_base = Tr4DatosF1.cargar_datos(cfg, P)
    covers = Tr4DatosF1.cargar_coberturas(shared_base)
    shared = j != 1 && e == 2 ? M.DatosE2(shared_base, covers) : shared_base
    original_base = j != 1 && e == 2 ? data.base : data
    @test keys(original_base) == keys(shared_base)
    @test isequal(data.raw, shared.raw)
    @test isequal(data.history, shared.history)
    @test isequal(data.frozen, shared.frozen)
    @test isequal(data.conditioning, shared.conditioning)
    @test isequal(data.demographic, shared.demographic)
    @test typeof(data.history_provider) === typeof(shared.history_provider)
    @test C.verificar_fuentes(data) && Tr4DatosF1.verificar_fuentes(shared)
    @test covers[2017]["coverage_f"] == 0.9921
    if j != 1 && e == 2
        @test isequal(data.coberturas, covers)
    end
    initial = C.estado_inicio(data, cfg)
    @test isequal(initial, Tr4DatosF1.estado_inicio(shared, cfg))
    @test initial == data.raw[e == 1 ? "state_2024" : "state_2016"]
    @test e != 2 || initial != data.raw["state_2024"]
    explicit = copy(data.raw["state_2024"])
    @test C.estado_inicio(data, cfg; estado_explicito=explicit) ==
        Tr4DatosF1.estado_inicio(shared, cfg; estado_explicito=explicit)
    @test isequal(collect(C.años_control(cfg)), collect(Tr4DatosF1.años_control(cfg)))
    horizon = Tr4DatosF1.horizonte(cfg)
    @test horizon.t0 == (e == 1 ? 8.0 : 0.0) && horizon.tf == 25.0
    @test horizon.controles == (e == 1 ? 17 : 25)
    @test_throws DomainError Tr4DatosF1.indice_anual(horizon.t0 - 1, cfg)
    @test_throws DomainError C.indice_anual(horizon.t0 - 1, cfg)
    @test_throws DomainError Tr4DatosF1.tasas_control(-1.0, shared, P)
    @test_throws DomainError C.tasas_control(-1.0, data)
    params, unpinned, references, physics, derivatives = [], [], [], [], []
    # Revisa cada año desde 2016, aunque E1 solo optimice desde 2024.
    for year in 2016:2040
        a, b = Float64(year - 2016), Float64(year - 2015)
        # Conserva el proveedor izquierdo en ambos extremos y comprueba las tres etapas GL3.
        for t in (a, nextfloat(a), a + 0.1127016653792583, a + 0.211, a + 0.5,
                a + 0.8872983346207417, prevfloat(b), b)
            old = C.tasas_control(t, data; annual_year=year)
            new = Tr4DatosF1.tasas_control(t, shared, P; annual_year=year)
            @test isequal(old, new)
            @test P.tasas_en(t, C.parametros_control(data; annual_year=year)) == old
            @test P.tasas_en(t, Tr4DatosF1.parametros_control(shared, P; annual_year=year)) == new
            push!(params, vcat([Float64(year), t], collect(values(old))))
        end
        old_derivative = ForwardDiff.derivative(t -> sum(values(C.tasas_control(t, data; annual_year=year))), a + 0.5)
        new_derivative = ForwardDiff.derivative(t -> sum(values(Tr4DatosF1.tasas_control(t, shared, P; annual_year=year))), a + 0.5)
        @test isequal(old_derivative, new_derivative)
        push!(derivatives, [Float64(year), old_derivative])
    end
    # Comprueba ambos lados de cada frontera global con la convencion sin año fijado.
    for boundary in 0.0:25.0, t in (prevfloat(boundary), boundary, nextfloat(boundary))
        0 <= t <= 25 || continue
        old, new = C.tasas_control(t, data), Tr4DatosF1.tasas_control(t, shared, P)
        @test isequal(old, new)
        push!(unpinned, vcat([t], collect(values(old))))
        if horizon.t0 <= t <= horizon.tf
            @test C.indice_anual(t, cfg) == Tr4DatosF1.indice_anual(t, cfg)
        end
    end
    controls, folder = controles_guardados(j, e)
    @test length(controls) == horizon.controles
    states = (data.raw["state_2016"], data.raw["state_2024"], [0.35, 0.4, 0.1, 0.05, 0.05, 0.05, 0.8, 0.2])
    # Contrasta limites J1 o referencias relativas J2/J3 para todos los controles anuales.
    for (index, year) in enumerate(C.años_control(cfg))
        a, t = Float64(year - 2016), Float64(year - 2016) + 0.5
        row = data.demographic[year - 2015]
        if j == 1
            upper = C.limite_control(a, data, cfg)
            @test isequal(upper, Tr4DatosF1.cobertura_a_tasa(cfg.c_max, row["w_f"], cfg.T_v))
            values_u = (0.0, 0.5upper, upper, controls[index])
            push!(references, [Float64(year), row["w_f"], cfg.c_max, upper, controls[index]])
            # Conserva las dos conversiones originales, sin limitar coberturas historicas por c_max.
            for c in (0.0, 0.5, cfg.c_max, 1.0)
                rate = C.cobertura_a_tasa(c, row["w_f"], cfg.T_v)
                @test isequal(rate, Tr4DatosF1.cobertura_a_tasa(c, row["w_f"], cfg.T_v))
                @test isequal(C.tasa_a_cobertura(rate, row["w_f"], cfg.T_v),
                    Tr4DatosF1.tasa_a_cobertura(rate, row["w_f"], cfg.T_v))
            end
        else
            c = year < 2024 ? covers[year]["coverage_f"] : 1.0
            old = M.referencia_anual(year, data)
            new = Tr4DatosF1.referencia_cobertura(year, shared, c; verificar_peso_guardado=year >= 2024)
            @test isequal(old, new)
            @test old.w == row["P15_19_f"] / row["P15_49_f"]
            values_u = (-1.0, 0.0, 1.0, controls[index])
            push!(references, vcat([Float64(year)], collect(values(old)), [controls[index]]))
            # Comprueba que la tasa aplicada utiliza la referencia una sola vez.
            for u in values_u
                @test isequal(M.tasa_aplicada(year, u, data), (1 + u)*new.k_ref)
            end
            if j == 3
                J3 = e == 1 ? Tr4J3E1 : Tr4J3E2
                @test J3.capacidad_anual(year, data) == new.w
            end
        end
        # Evalua estados y controles representativos y el vector anual aceptado sin integrar.
        for (state_index, x) in enumerate(states), u in values_u
            k = j == 1 ? u : M.tasa_aplicada(year, u, data)
            old_p = C.parametros_control(data; annual_year=year)
            new_p = Tr4DatosF1.parametros_control(shared, P; annual_year=year)
            dx = P.tr4_rhs_controlado(t, x, old_p, k)
            @test isequal(dx, P.tr4_rhs_controlado(t, x, new_p, k))
            flow = j == 1 ? collect(values(M.flujos_nuevos(t, x, data; annual_year=year))) :
                vcat(M.flujos_j2(t, x, u, year, data).epidemiologicos, M.flujos_j2(t, x, u, year, data).vacunacion)
            new_flow = j == 1 ? collect(values(M.flujos_nuevos(t, x, shared; annual_year=year))) :
                vcat(M.flujos_j2(t, x, u, year, shared).epidemiologicos, M.flujos_j2(t, x, u, year, shared).vacunacion)
            @test isequal(flow, new_flow)
            mayer = mayer_caso(j, e, t, x, u, data, cfg, year)
            @test isequal(mayer, mayer_caso(j, e, t, x, u, shared, cfg, year))
            push!(physics, vcat([Float64(year), Float64(state_index), u, k], dx, flow, mayer))
        end
    end
    # Registra rutas y huellas efectivas, manteniendo todos los campos numericos de configuracion.
    configuration = Dict(string(field) => para_toml(getproperty(cfg, field)) for field in fieldnames(typeof(cfg)))
    return Dict("initial" => initial, "historical_state_2024" => data.raw["state_2024"],
        "configuration" => configuration, "raw_sha256" => firma_tablas(data.raw),
        "history_sha256" => bytes2hex(sha256(reinterpret(UInt8, vec(data.history.x)))),
        "snapshot_sha256" => bytes2hex(sha256(read(cfg.instantanea))),
        "source_paths" => data.raw["provenance"]["paths"], "source_sha256" => data.raw["provenance"]["sha256"],
        "covers" => para_toml(covers), "horizon" => para_toml(horizon), "control_reference" => folder,
        "parameters" => params, "boundaries" => unpinned, "annual_references" => references,
        "physics" => physics, "temporal_derivatives" => derivatives,
        "units" => ["time: years since 2016", "rates: year^-1", "states: sex-specific normalized reference population", "coverages and weights: fractions"])
end

observations = Dict{String,Any}()
pruebas = @testset "Etapa 2: equivalencia F1 $(FASE_F1), sin optimizar" begin
    # Comprueba las seis combinaciones con la misma matriz de tiempos, estados y controles.
    for j in 1:3, e in 1:2
        observations["J$(j)_E$(e)"] = observar_caso(j, e)
    end
    if FASE_F1 == "posterior"
        previous = TOML.parsefile(ARCHIVO_OBSERVACIONES)
        # Detiene la migracion ante cualquier diferencia de valor, signo de cero, ruta o convencion.
        for name in sort(collect(keys(observations))), key in sort(collect(keys(observations[name])))
            @test isequal(observations[name][key], previous[name][key])
        end
    end
end

if FASE_F1 == "previa"
    # Congela las observaciones de los proveedores originales antes de conectar los adaptadores.
    open(ARCHIVO_OBSERVACIONES, "w") do io
        TOML.print(io, observations; sorted=true)
    end
end
report = Dict("accepted" => true, "phase" => FASE_F1, "optimizer_used" => false, "ode_used" => false,
    "test_counts" => sprint(show, Test.get_test_counts(pruebas)), "cases" => sort(collect(keys(observations))),
    "observations_sha256" => bytes2hex(sha256(read(ARCHIVO_OBSERVACIONES))),
    "snapshot_sha256" => observations["J1_E1"]["snapshot_sha256"],
    "historical_2017_coverage" => 0.9921, "future_nominal_reference" => 1.0,
    "intermediate_state_constraint_added" => false, "comparison" => "isequal; no se relajan tolerancias",
    "julia_version" => string(VERSION))
open(INFORME_F1, "w") do io
    TOML.print(io, report; sorted=true)
end
println("Informe: ", INFORME_F1)
