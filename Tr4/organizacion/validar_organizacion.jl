# Valida carga, configuración y rutas; no integra estados, no transcribe y no ejecuta optimizadores.
using Test, TOML, SHA
const TR4_VALIDACION = normpath(joinpath(@__DIR__, ".."))
length(ARGS) == 1 || error("Uso: validar_organizacion.jl carpeta_auditoria")
const AUDITORIA_VALIDACION = abspath(only(ARGS))
ENV["GKSwstype"] = "100"

# Carga las declaraciones originales de J1 en un ámbito independiente para comparar sus valores.
module OriginalJ1
include(joinpath(Main.TR4_VALIDACION, "f0_f1.jl"))
include(joinpath(Main.AUDITORIA_VALIDACION, "referencia", "j1_configuracion.jl"))
end

# Carga los consumidores reales sin ejecutar sus puntos de entrada.
module ActualJ1
include(joinpath(Main.TR4_VALIDACION, "tr4_control_directo.jl"))
end
module ActualJ2
include(joinpath(Main.TR4_VALIDACION, "experimentos", "J2", "E1_inicio_2024", "j2_controles_fijos.jl"))
end
module ActualOptJ2
include(joinpath(Main.TR4_VALIDACION, "experimentos", "J2", "E1_inicio_2024", "optimizacion", "optimizacion_j2.jl"))
end
module ArchivoE1
include(joinpath(Main.TR4_VALIDACION, "experimentos", "J1", "E1_inicio_2024", "codigo", "tr4_control_directo.jl"))
end
module ArchivoE2
include(joinpath(Main.TR4_VALIDACION, "experimentos", "J1", "E2_inicio_2016", "refinamientos", "malla_4", "run_20261127T230228745842Z", "codigo", "refinar_e2.jl"))
end

const C1 = ActualJ1.Tr4ControlDirecto
const C2 = ActualJ2.Tr4J2E1
const O2 = ActualOptJ2.OptimizacionJ2E1

# Detecta errores sintácticos en Julia sin ejecutar el contenido de cada archivo analizado.
function contiene_error(expr)
    expr isa Expr || return false
    expr.head in (:error, :incomplete) && return true
    return any(contiene_error, expr.args)
end

# Comprueba que el código científico y las configuraciones separadas se puedan cargar de forma independiente.
function validar()
    cfg1 = C1.ConfiguracionControl()
    original = OriginalJ1.Tr4Configuracion.ConfiguracionControl()
    data1 = C1.cargar_datos(cfg1)
    data_original = OriginalJ1.Tr4Configuracion.cargar_datos(
        OriginalJ1.Tr4Configuracion.ConfiguracionControl(instantanea=cfg1.instantanea))
    data2 = C2.cargar_f1()
    summary = Dict{String,Any}("simulations_executed" => false, "optimizers_executed" => false,
        "transcriptions_executed" => false, "canonical_J1" => joinpath(TR4_VALIDACION, "configuracion_control", "J1"),
        "canonical_J2" => joinpath(TR4_VALIDACION, "configuracion_control", "J2"))
    @testset "Organización y configuraciones: sin ejecutar experimentos" begin
        # Compara todos los valores originales de J1; solo cambia la ubicación de su entrada F1.
        for field in fieldnames(typeof(cfg1))
            field == :instantanea && continue
            @test getproperty(cfg1, field) == getproperty(original, field)
        end
        @test isfile(cfg1.instantanea)
        @test cfg1.c_max == 0.99
        @test cfg1.pesos.B == 6.0
        @test C2.B2 == 6.0
        @test C2.PESOS == (10.0, 10.0, 3.0, 3.0, 1.0)
        @test C2.ANIOS == 2024:2040
        @test C2.OPCIONES == (reltol=1e-11, abstol=1e-13, dtmax=0.1)
        @test O2.UMBRAL_REFERENCIA == 6.118284656
        @test O2.TOL_COSTO == 1e-7
        @test O2.TOL_ESTADO == 1e-7
        @test data1.raw["theta"] == data_original.raw["theta"] == data2.raw["theta"]
        @test data1.raw["conditioning"] == data2.raw["conditioning"]
        @test data1.raw["frozen"] == data2.raw["frozen"]
        @test data1.raw["state_2024"] == data2.raw["state_2024"]
        @test data1.raw["state_2016"] == data2.raw["state_2016"]
        @test C1.Tr4Configuracion.estado_inicio(data1, cfg1) == data1.raw["state_2024"]
        # Verifica los perfiles seleccionados y las huellas reales de ambos archivos históricos de J1.
        for id in (:E1, :E2)
            selected = C1.seleccionar_experimento(id)
            @test isdir(selected.raiz)
            @test isdir(selected.referencia)
            @test occursin(joinpath("experimentos", "J1"), selected.raiz)
            @test C1.Tr4Configuracion.verificar_experimento(selected)
            archived = TOML.parsefile(joinpath(selected.raiz, "configuracion", "perfil.toml"))
            # Compara todas las decisiones científicas y numéricas frente a los perfiles históricos.
            for key in ("weights", "parameters", "conditioning", "frozen", "numerical", "state_initial",
                        "start_year", "terminal_year", "c_max", "T_v", "demography_mode")
                @test selected.perfil[key] == archived[key]
            end
            @test selected.subintervalos_por_año == (id == :E1 ? 1 : 4)
        end
        # Evalúa proveedores de parámetros, sin resolver ninguna ecuación diferencial.
        for t in (0.0, 2.5, 5.5, 6.0, 7.5, 8.0, 8.5, 16.25, 24.5, 25.0)
            p1 = C1.Tr4Configuracion.tasas_control(t, data1)
            po = OriginalJ1.Tr4Configuracion.tasas_control(t, data_original)
            p2 = C2.Tr4Configuracion.tasas_control(t, data2)
            @test p1 == po == p2
        end
        @test C2.validar_controles(fill(-1.0, 17)) == fill(-1.0, 17)
        @test C2.validar_controles(fill(1.0, 17)) == fill(1.0, 17)
        @test_throws ArgumentError C2.validar_controles(fill(1.01, 17))
        # Comprueba las referencias guardadas mediante aritmética de configuración, sin recalcular trayectorias.
        source_rates = joinpath(TR4_VALIDACION, "experimentos", "J2", "E1_inicio_2024", "resultados",
            "run_20261204T030659601Z", "tasas_anuales.csv")
        lines = readlines(source_rates)
        position = findfirst(==("k_ref_year_minus1"), split(first(lines), ','))
        # Mantiene las diecisiete tasas de referencia y los tres extremos de control existentes.
        for (i, year) in enumerate(C2.ANIOS)
            ref = C2.referencia_anual(year, data2)
            expected = parse(Float64, split(lines[i + 1], ',')[position])
            @test ref.k_ref == expected
            @test C2.tasa_aplicada(year, -1.0, data2) == 0.0
            @test C2.tasa_aplicada(year, 0.0, data2) == expected
            @test C2.tasa_aplicada(year, 1.0, data2) == 2expected
        end
        # Construye solo las declaraciones de los problemas; no crea semillas integradas ni NLP.
        @test !isnothing(C1.construir_problema(data1, cfg1))
        @test !isnothing(O2.construir_problema(data2, C2.Tr4Configuracion.ConfiguracionControl()))
        fixed_preservation = C2.verificar_preservacion()
        optimized_preservation = O2.verificar_preservacion()
        summary["J2_fixed_preservation"] = fixed_preservation
        summary["J2_optimization_preservation"] = optimized_preservation
        @test fixed_preservation["accepted"]
        @test optimized_preservation["accepted"]
        @test isempty(readdir(joinpath(TR4_VALIDACION, "experimentos", "J2", "E2_inicio_2016")))
        files_checked = 0
        # Analiza todos los archivos Julia actuales sin ejecutar scripts de pruebas o experimentos antiguos.
        for (folder, _, files) in walkdir(TR4_VALIDACION)
            startswith(folder, joinpath(TR4_VALIDACION, "organizacion")) && continue
            # El análisis conserva también las copias de código de las ejecuciones históricas.
            for file in filter(name -> endswith(name, ".jl"), files)
                @test !contiene_error(Meta.parseall(read(joinpath(folder, file), String)))
                files_checked += 1
            end
        end
        summary["Julia_files_parsed"] = files_checked
    end
    summary["accepted"] = true
    destination = joinpath(AUDITORIA_VALIDACION, "validacion_configuraciones_julia.toml")
    open(destination, "w") do io
        TOML.print(io, summary; sorted=true)
    end
    println("Validación de configuración y dependencias: ", destination)
end

validar()
