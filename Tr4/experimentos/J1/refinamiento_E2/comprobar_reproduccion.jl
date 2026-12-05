using TOML, Test
length(ARGS)==1 || error("Indicar la copia preparada")
const ROOT = abspath(ARGS[1])
# Carga las definiciones en el ámbito global antes de compilar la comprobación.
include(joinpath(ROOT,"codigo","refinar_e2.jl"))
const R = RefinamientoE2

# Comprueba las fuentes locales de una reproducción sin construir ni resolver el NLP.
function comprobar(root)
    profile = TOML.parsefile(joinpath(root,"configuracion","perfil.toml"))
    original = TOML.parsefile(joinpath(root,"configuracion","datos_control_f1_original.toml"))
    directory = joinpath(root,"verificacion_entrada")
    mkpath(directory)
    path = joinpath(directory,"entrada_runtime.toml")
    entry = isfile(path) ? path : R.preparar_entrada(root,directory)
    cfg = R.configuracion_perfil(profile,entry)
    data = R.C.cargar_datos(cfg)
    @testset "Reproducción portable sin optimizar" begin
        @test R.verificar_archivo(root)
        @test R.Q.estado_inicio(data,cfg)==profile["state_initial"]
        @test data.raw["theta"]==original["theta"]
        @test data.raw["demography"]==original["demography"]
        @test data.raw["provenance"]["sha256"]==original["provenance"]["sha256"]
        @test R.Q.verificar_fuentes(data)
    end
    report = Dict("optimizer_used"=>false,"tests_passed"=>6,"source"=>root,
        "script_path"=>@__FILE__,"script_sha256"=>R.huella(@__FILE__),
        "runtime_input_sha256"=>R.huella(entry))
    R.escribir_toml(joinpath(directory,"verificacion.toml"),report)
    println("Fuentes locales y condiciones científicas verificadas sin optimización: ",root)
end

# Verifica únicamente la copia preparada que se indicó explícitamente.
if abspath(PROGRAM_FILE)==@__FILE__
    comprobar(ROOT)
end

