# Comprueba exportadores en los modulos reales sin invocar lanzadores, ODE ni optimizadores.
using Test, TOML, SHA, Dates
ENV["GKSwstype"] = "100"
using Plots

const RAIZ_EXPORTACION = normpath(joinpath(@__DIR__, "..", ".."))
length(ARGS) == 1 || error("Uso: exportacion_figuras.jl carpeta_de_preservacion_nueva")
const AUDITORIA_EXPORTACION = abspath(only(ARGS))
const RAIZ_PRUEBAS = joinpath(@__DIR__, "salidas_exportacion")
startswith(relpath(AUDITORIA_EXPORTACION, RAIZ_PRUEBAS), "..") &&
    error("La auditoria debe estar dentro de pruebas/salidas_exportacion")
isfile(joinpath(AUDITORIA_EXPORTACION, "preservacion_antes.json")) || error("Falta la captura previa")
const SALIDAS_EXPORTACION = joinpath(AUDITORIA_EXPORTACION,
    "figuras_prueba_" * Dates.format(Dates.now(Dates.UTC), dateformat"yyyymmddTHHMMSSsss"))
ispath(SALIDAS_EXPORTACION) && error("Las salidas de prueba ya existen")
mkdir(SALIDAS_EXPORTACION)

# Carga los consumidores reales; incluir estos modulos no ejecuta sus funciones resolver/ejecutar.
for relative in ("Tr4/tr4_control_directo.jl",
        "Tr4/experimentos/J2/E1_inicio_2024/optimizacion/optimizacion_j2.jl",
        "Tr4/experimentos/J2/E2_inicio_2016/optimizacion_e2.jl",
        "Tr4/experimentos/J3/E1_inicio_2024/j3_e1.jl",
        "Tr4/experimentos/J3/E2_inicio_2016/j3_e2.jl")
    println("Cargando sin ejecutar: ", relative)
    flush(stdout)
    include(joinpath(RAIZ_EXPORTACION, relative))
end

# Aisla el exportador anterior completo, conservado antes de editar, como referencia de Plots.
module ExportacionAnterior
end
Base.include(ExportacionAnterior, joinpath(AUDITORIA_EXPORTACION, "originales", "Tr4",
    "experimentos", "J2", "E1_inicio_2024", "optimizacion", "figuras_j2.jl"))

# Evita cargar el motor desde la copia grafica anterior; solo se usa su constructor de paneles.
module PanelesAnteriores
const Tr4F0F1 = nothing
const Tr4Configuracion = nothing
const analizar_contador_tr4 = nothing
end
Base.include(PanelesAnteriores, joinpath(AUDITORIA_EXPORTACION, "originales", "Tr4", "graficar_control.jl"))

# Captura datos y opciones de dibujo para detectar cambios de contenido durante la exportacion.
function firma_figura(fig)
    # Recorre las series sin capturar los identificadores internos del backend grafico.
    return (size=fig[:size], dpi=fig[:dpi],
        series=[(x=deepcopy(s[:x]), y=deepcopy(s[:y]), label=s[:label],
            tipo=s[:seriestype], color=s[:linecolor]) for s in fig.series_list])
end

# Construye una figura pequena con etiquetas en ingles y opciones de exportacion conocidas.
function figura_prueba()
    return plot([2016.0, 2017.0, 2018.0], [0.0, 2.0, 1.0];
        title="Export validation", xlabel="Year", ylabel="Test values", label="Reference",
        size=(640, 480), dpi=100, linewidth=3, color=:royalblue, legend=:topright)
end

# Recupera la trayectoria aceptada exclusivamente para comparar los paneles J1 anteriores y actuales.
function figura_j1_guardada(constructor, experimento=:E1)
    reference = experimento == :E1 ?
        joinpath("E1_inicio_2024", "resultados", "run_20261127T191411799Z") :
        joinpath("E2_inicio_2016", "refinamientos", "malla_4", "run_20261127T230228745842Z", "resultados")
    path = joinpath(RAIZ_EXPORTACION, "Tr4", "experimentos", "J1", reference, "trayectoria_controlada.csv")
    # Lee todos los estados guardados; no reintegra, interpola ni cambia sus unidades.
    rows = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end] if !isempty(line)]
    values = reduce(vcat, permutedims.(rows))
    cfg = (año_inicio=experimento == :E1 ? 2024 : 2016, año_terminal=2041)
    return constructor(values[:, 2], values[:, 3:10], cfg)
end

const COMPARACIONES = Dict{String,Any}[]
const GENERADOS = String[]
const CONSUMIDORES = (("J1", Tr4ControlDirecto), ("J2_E1", OptimizacionJ2E1),
    ("J2_E2", OptimizacionJ2E2), ("J3_E1", Tr4J3E1), ("J3_E2", Tr4J3E2))

pruebas = @testset "Etapa 1: exportacion compartida, sin optimizar" begin
    # Verifica la importacion directa y exporta desde cada modulo real hacia carpetas nuevas.
    for (name, consumer) in CONSUMIDORES
        @test consumer.guardar_figura === consumer.Tr4ExportacionFiguras.guardar_figura
        @test parentmodule(consumer.guardar_figura) === consumer.Tr4ExportacionFiguras
        folder = joinpath(SALIDAS_EXPORTACION, name)
        mkdir(folder)
        fig = figura_prueba()
        before = firma_figura(fig)
        accumulated = ["entrada_previa"]
        generated = consumer.guardar_figura(fig, relpath(folder), "exportacion_prueba", accumulated)
        @test generated == [joinpath(folder, "exportacion_prueba.png"), joinpath(folder, "exportacion_prueba.pdf")]
        @test all(isabspath, generated)
        @test all(isfile, generated)
        @test all(p -> filesize(p) > 100, generated)
        @test accumulated == vcat(["entrada_previa"], generated)
        @test firma_figura(fig) == before
        append!(GENERADOS, generated)
        # Captura ambas huellas para probar que el rechazo no altera archivos ya existentes.
        hashes = [bytes2hex(sha256(read(p))) for p in generated]
        @test_throws ErrorException consumer.guardar_figura(fig, folder, "exportacion_prueba", accumulated)
        @test accumulated == vcat(["entrada_previa"], generated)
        @test hashes == [bytes2hex(sha256(read(p))) for p in generated]
        @test length(readdir(folder)) == 2
    end

    exporter = Tr4ControlDirecto.guardar_figura
    formats = joinpath(SALIDAS_EXPORTACION, "formatos_y_colisiones")
    mkdir(formats)
    fig = figura_prueba()
    png_only = exporter(fig, formats, "estados_epidemiologicos"; formatos=("png",))
    @test png_only == [joinpath(formats, "estados_epidemiologicos.png")]
    @test !ispath(joinpath(formats, "estados_epidemiologicos.pdf"))
    pdf_only = exporter(fig, formats, "solo_pdf"; formatos=("pdf",))
    append!(GENERADOS, vcat(png_only, pdf_only))
    @test pdf_only == [joinpath(formats, "solo_pdf.pdf")]
    occupied = joinpath(formats, "bloqueada.pdf")
    cp(only(pdf_only), occupied)
    occupied_hash = bytes2hex(sha256(read(occupied)))
    accumulated = String[]
    @test_throws ErrorException exporter(fig, formats, "bloqueada", accumulated)
    @test !ispath(joinpath(formats, "bloqueada.png"))
    @test isempty(accumulated)
    @test bytes2hex(sha256(read(occupied))) == occupied_hash
    directory_collision = joinpath(formats, "directorio.png")
    mkdir(directory_collision)
    @test_throws ErrorException exporter(fig, formats, "directorio")
    @test isdir(directory_collision)
    @test_throws ArgumentError exporter(fig, joinpath(formats, "no_existe"), "prueba")
    @test !ispath(joinpath(formats, "no_existe"))
    @test_throws ArgumentError exporter(fig, formats, "../fuera")
    @test_throws ArgumentError exporter(fig, formats, "prueba"; formatos=("svg",))
    @test_throws ArgumentError exporter(fig, formats, "prueba"; formatos=())
    @test_throws ArgumentError exporter(fig, formats, "prueba"; formatos=("png", "png"))

    # Contrasta el exportador anterior y el nuevo con la misma figura y las mismas opciones de Plots.
    for (name, current, previous) in (("figura_simple", figura_prueba(), figura_prueba()),
            ("paneles_J1_E1", figura_j1_guardada(Tr4ControlDirecto.figura_estados_tr4),
                figura_j1_guardada(PanelesAnteriores.figura_estados_tr4)),
            ("paneles_J1_E2", figura_j1_guardada(Tr4ControlDirecto.figura_estados_tr4, :E2),
                figura_j1_guardada(PanelesAnteriores.figura_estados_tr4, :E2)))
        @test firma_figura(current) == firma_figura(previous)
        old_folder = joinpath(SALIDAS_EXPORTACION, name * "_anterior")
        new_folder = joinpath(SALIDAS_EXPORTACION, name * "_comun")
        mkdir(old_folder)
        mkdir(new_folder)
        old_paths = String[]
        ExportacionAnterior.guardar_figura(previous, old_folder, name, old_paths)
        new_paths = exporter(current, new_folder, name)
        @test firma_figura(current) == firma_figura(previous)
        append!(GENERADOS, vcat(old_paths, new_paths))
        push!(COMPARACIONES, Dict("name" => name, "previous" => old_paths, "current" => new_paths))
    end
end

report = Dict("accepted" => true, "optimizer_used" => false, "ode_used" => false,
    "julia_version" => string(VERSION), "Plots_version" => string(pkgversion(Plots)),
    "test_counts" => sprint(show, Test.get_test_counts(pruebas)),
    "consumers" => collect(first.(CONSUMIDORES)), "generated_paths" => GENERADOS,
    "comparisons" => COMPARACIONES, "J1_formats_preserved" => ["png"],
    "J2_J3_formats_preserved" => ["png", "pdf"])
const INFORME_EXPORTACION = joinpath(AUDITORIA_EXPORTACION, "informe_julia_aceptado.toml")
ispath(INFORME_EXPORTACION) && error("El informe aceptado ya existe")
open(INFORME_EXPORTACION, "w") do io
    TOML.print(io, report; sorted=true)
end
println("Informe Julia: ", INFORME_EXPORTACION)
