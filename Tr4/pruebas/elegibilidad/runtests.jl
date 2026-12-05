using Test, TOML, SHA, Dates

include(joinpath(@__DIR__,"..","..","elegibilidad","acoplamiento_candidato.jl"))
include(joinpath(@__DIR__,"..","..","elegibilidad","plan_rutas_j1.jl"))
const A = Tr4AcoplamientoCandidato
const K = A.Tr4CohortesElegibles
const TR4 = normpath(joinpath(@__DIR__,"..",".."))

# Lee una serie literal original sin importar Python ni recalcular parámetros demográficos.
function serie_demografica(name)
    path = normpath(joinpath(TR4,"..","..","Python_HPV","src","hpv","parameters","demography.py"))
    pattern = Regex("\\\""*name*"\\\": \\((.*?)\\n    \\)","s")
    matched = match(pattern,read(path,String))
    matched===nothing && error("Serie demográfica no encontrada: "*name)
    raw = replace(matched.captures[1],r"#[^\n]*"=>"")
    return [parse(Int,m.match) for m in eachmatch(r"\d+",raw)]
end

const DEMO = TOML.parsefile(joinpath(TR4,"pruebas","datos_control_f1.toml"))["demography"]
const P45 = serie_demografica("P45_49_f")
const NF = serie_demografica("Nf_datos")
const MORTALIDADES = Dict(d["year"]=>d["J_df"]-P45[i]/5/NF[i] for (i,d) in enumerate(DEMO))

# Ejecuta primero las pruebas aisladas y después las epidemiológicas; guarda informes nuevos.
function ejecutar(baseline)
    before = TOML.parsefile(baseline)["files"]
    report = dirname(baseline)
    paths = [joinpath(report,n) for n in ("validacion_etapa1.toml","plan_rutas_j1.toml","manifiesto_etapa1.toml")]
    any(ispath,paths) && error("No se sobrescriben informes de pruebas anteriores")
    plan = Tr4PlanRutasJ1.planificar_rutas()
    summary = @testset "Etapa 1: elegibilidad J1" begin
        include("aisladas.jl")
        include("integracion.jl")
        @testset "Rutas previstas y preservación" begin
            @test plan["moves_performed"]==0 && plan["copies_performed"]==0
            @test !plan["executed"] && !plan["current_selector_modified"]
            @test length(plan["mappings"])==8
            @test all(m->m["source_exists"],filter(m->m["historical"],plan["mappings"]))
            @test all(m->!m["destination_exists"],plan["mappings"])
            # Revisa todos los archivos anteriores, incluidas fuentes, experimentos, figuras y ejemplos.
            for (path,expected) in before
                @test isfile(path) && bytes2hex(sha256(read(path)))==expected
            end
        end
    end
    counts = Test.get_test_counts(summary)
    validation = Dict("accepted_stage1"=>true,"test_summary"=>sprint(show,counts),
        "preexisting_files_verified"=>length(before),"all_preexisting_files_unchanged"=>true,
        "cohort_mechanism_tested"=>true,"local_epidemiological_integration_tested"=>true,
        "global_age_demography_closed"=>false,"demographic_counterexample_detected"=>true,
        "e3_e4_ready_to_optimize"=>false,"optimizer_used"=>false,"figures_generated"=>false,
        "scientific_family"=>"J1","relative_control_implemented"=>false,
        "age_transport"=>"Exact birthdays for supplied cohort nodes; midpoint discretization of continuous entry; explicit resolution",
        "initial_clinical_age_distribution"=>"Not inferred; must be supplied or approved separately",
        "decision_pending"=>"Allocation of Of-related aggregate exits without attributing them to young mortality",
        "integration"=>"Vern9(lazy=false); original rtol=1e-11 atol=1e-13; synthetic intervals only",
        "julia_version"=>string(VERSION))
    open(paths[1],"w") do io
        TOML.print(io,validation;sorted=true)
    end
    open(paths[2],"w") do io
        TOML.print(io,plan;sorted=true)
    end
    files = vcat([joinpath(TR4,"elegibilidad",n) for n in ("cohortes.jl","acoplamiento_candidato.jl","plan_rutas_j1.jl","formulacion_etapa1.txt")],
        [joinpath(@__DIR__,n) for n in ("aisladas.jl","integracion.jl","runtests.jl")])
    metadata = Dict("scientific_family"=>"J1","stage"=>1,"preservation_snapshot"=>abspath(baseline),
        "preservation_snapshot_sha256"=>bytes2hex(sha256(read(baseline))),
        "new_code_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in files),
        "scientific_files_modified"=>String[],"optimizations_performed"=>0,"moves_performed"=>0,
        "validation_path"=>paths[1],"route_plan_path"=>paths[2],
        "output_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in paths[1:2]))
    open(paths[3],"w") do io
        TOML.print(io,metadata;sorted=true)
    end
    println("Informe: ",report)
    println("Pruebas: ",counts)
    println("Cierre demográfico global pendiente; E3/E4 no habilitados para optimizar.")
end

# Requiere la instantánea de preservación creada antes de editar y nunca llama a un optimizador.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Uso: runtests.jl huellas_previas.toml")
    ejecutar(abspath(only(ARGS)))
end
