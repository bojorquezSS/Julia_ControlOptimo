# Regenera exclusivamente las figuras de una solución aceptada; nunca llama a Ipopt.
using TOML, SHA, Dates, Test
include("optimizacion_j2.jl")
const OPT = OptimizacionJ2E1

# Verifica el costo de la política guardada y crea figuras en una carpeta nueva.
function regenerar(folder)
    report_path = joinpath(folder, "validacion.toml")
    report = TOML.parsefile(report_path)
    report["accepted"] || error("La solución de origen no está aceptada")
    OPT.verificar_preservacion()["accepted"] || error("Falló la preservación inicial")
    controls = [parse(Float64, split(line, ',')[6]) for line in readlines(joinpath(folder, "control_anual.csv"))[2:end]]
    controls == report["optimal_controls"] || error("Los controles guardados no coinciden")
    data = OPT.FIJOS.cargar_f1()
    replay = OPT.FIJOS.simular(controls, data)
    reference = OPT.FIJOS.simular(zeros(17), data)
    cost_error = abs(replay.final[16] - report["metrics"]["reintegrated_cost"])
    cost_error <= 1e-11 || error("La política no reproduce el costo aceptado")
    policies = OPT.preparar_comparaciones(replay, reference, data)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    figures = OPT.generar_figuras(policies, controls, data, stamp)
    preservation = OPT.verificar_preservacion()
    destination = joinpath(@__DIR__, "resultados", "figuras_" * stamp)
    mkdir(destination)
    sources = [@__FILE__, joinpath(@__DIR__, "figuras_j2.jl")]
    metadata = Dict("accepted" => preservation["accepted"] && cost_error <= 1e-11,
        "source_accepted_run" => abspath(folder), "source_validation_sha256" => bytes2hex(sha256(read(report_path))),
        "optimizer_used" => false, "cost_reproduction_error" => cost_error,
        "figure_paths" => figures, "preservation" => preservation,
        "source_paths" => sources, "source_sha256" => [bytes2hex(sha256(read(path))) for path in sources])
    OPT.FIJOS.escribir_toml(joinpath(destination, "figuras_definitivas.toml"), metadata)
    OPT.FIJOS.escribir_csv(joinpath(destination, "archivos_creados.csv"), ["absolute_path"],
        [[path] for path in vcat(sources, figures, joinpath(destination, "figuras_definitivas.toml"))])
    @testset "Figuras definitivas sin nueva optimización" begin
        @test metadata["accepted"]
        @test length(figures) == 10
        @test cost_error <= 1e-11
        # Comprueba los cinco PNG y los cinco PDF guardados con rutas independientes.
        for path in figures
            @test isfile(path) && filesize(path) > 1000
        end
        @test OPT.verificar_preservacion()["accepted"]
    end
    println("Figuras definitivas: ", dirname(first(figures)))
    println("Manifiesto: ", joinpath(destination, "figuras_definitivas.toml"))
end

length(ARGS) == 1 || error("Uso: regenerar_figuras.jl carpeta_de_resultados_aceptados")
regenerar(abspath(ARGS[1]))
