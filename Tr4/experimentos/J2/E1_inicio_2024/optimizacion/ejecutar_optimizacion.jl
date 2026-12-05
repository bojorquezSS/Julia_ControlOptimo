# Ejecuta la optimización autorizada de J2-E1 y acepta únicamente resultados validados.
using Test
include("optimizacion_j2.jl")
using .OptimizacionJ2E1

result = OptimizacionJ2E1.ejecutar()

@testset "J2-E1: optimización local y validación independiente" begin
    @test result.report["accepted"]
    @test !result.report["global_optimality_claimed"]
    @test result.report["preservation"]["accepted"]
    # Expone cada criterio de aceptación con un nombre legible si falla.
    for (name, passed) in sort!(collect(result.report["checks"]); by=first)
        @testset "$name" begin
            @test passed
        end
    end
    # Conserva todos los criterios científicos de la etapa 2 para la nueva política.
    for (name, passed) in sort!(collect(result.report["independent_policy_checks"]); by=first)
        @testset "$name" begin
            @test passed
        end
    end
    @test length(result.result.U) == 17
    @test result.validation.replay.final[16] <= 6.118284656 + 1e-7
    @test length(result.report["figure_paths"]) == 10
    # Comprueba que todas las tablas exportadas mantengan una estructura CSV coherente.
    for (folder, _, files) in walkdir(result.folder)
        # Inspecciona únicamente los artefactos de esta ejecución nueva.
        for name in filter(name -> endswith(name, ".csv"), files)
            lines = readlines(joinpath(folder, name))
            columns = length(split(first(lines), ','))
            @test all(line -> length(split(line, ',')) == columns, Iterators.drop(lines, 1))
        end
    end
    @test OptimizacionJ2E1.verificar_preservacion()["accepted"]
end
