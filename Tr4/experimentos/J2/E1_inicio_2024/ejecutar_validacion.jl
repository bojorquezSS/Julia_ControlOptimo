# Ejecuta únicamente políticas fijas; este archivo no ofrece una opción de optimización.
using Test
include("j2_controles_fijos.jl")
using .Tr4J2E1

result = ejecutar_validacion()

@testset "Tr4 J2-E1: políticas fijas y preservación" begin
    @test result.informe["accepted"]
    @test result.informe["provider"]["accepted"]
    @test result.informe["preservation"]["accepted"]
    # Verifica cada criterio numérico de las tres políticas y expone su nombre al fallar.
    for case in result.casos
        @testset "$(case.name)" begin
            # Los criterios incluyen balances, continuidad, flujos y costo independiente.
            for (name, passed) in sort!(collect(case.validation.checks); by=first)
                @testset "$name" begin
                    @test passed
                end
            end
        end
    end
    @test_throws DimensionMismatch validar_controles(zeros(16))
    @test_throws ArgumentError validar_controles(fill(NaN, 17))
    @test_throws ArgumentError validar_controles(fill(1.001, 17))
    @test_throws ArgumentError tasa_aplicada(2024, -1.001, result.datos)
    @test_throws ArgumentError referencia_anual(2023, result.datos)
    @test referencia_anual(2024, result.datos).k_ref ≈ 0.1693545254 atol=5e-11
    @test referencia_anual(2040, result.datos).k_ref ≈ 0.1452481642 atol=5e-11
    # Comprueba todas las tasas y la ausencia de recorte por cobertura nominal equivalente.
    for year in Tr4J2E1.ANIOS
        ref = referencia_anual(year, result.datos)
        @test tasa_aplicada(year, -1, result.datos) == 0
        @test tasa_aplicada(year, 0, result.datos) == ref.k_ref
        @test tasa_aplicada(year, 1, result.datos) == 2ref.k_ref
        @test -expm1(-ref.k_ref) ≈ ref.w atol=1e-15
        @test -expm1(-2ref.k_ref) / ref.w > 1
    end
    # Confirma que la ejecución no cargó los módulos de optimización de J1 ni elegibilidad.
    loaded_names = string.(nameof.(collect(values(Base.loaded_modules))))
    @test !("OptimalControl" in loaded_names)
    @test !("NLPModelsIpopt" in loaded_names)
    @test all(name -> !occursin("Elegibilidad", name), loaded_names)
    @test Tr4J2E1.verificar_preservacion()["accepted"]
    # Valida el contrato de las tablas exportadas, incluidos los ocho nombres de estado.
    state_names = ["Sf", "Vf", "If", "L", "H", "Cf", "Sm", "Im"]
    @test split(readline(joinpath(result.carpeta, "estados_finales.csv")), ',') == vcat(["policy"], state_names)
    @test length(readlines(joinpath(result.carpeta, "tasas_anuales.csv"))) == 18
    # Comprueba que cada CSV tenga el mismo número de columnas en cabecera y filas.
    for (folder, _, files) in walkdir(result.carpeta)
        # Inspecciona únicamente tablas producidas por esta ejecución.
        for name in filter(name -> endswith(name, ".csv"), files)
            lines = readlines(joinpath(folder, name))
            columns = length(split(first(lines), ','))
            @test all(row -> length(split(row, ',')) == columns, Iterators.drop(lines, 1))
            if name == "trayectoria.csv"
                @test split(first(lines), ',')[6:13] == state_names
                @test length(lines) == 1 + 17 * 201
            elseif name == "anual.csv"
                @test length(lines) == 18
            end
        end
    end
end
