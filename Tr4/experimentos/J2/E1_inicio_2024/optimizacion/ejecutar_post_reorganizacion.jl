# Reutiliza las pruebas y el optimizador existentes; solo organiza salidas nuevas y exige la validación previa.
using TOML, SHA, Test

const TR4_POST = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
const E1_POST = normpath(joinpath(@__DIR__, ".."))
const AUDITORIA_POST = joinpath(TR4_POST, "organizacion", "run_20261204T194633509678Z")
const ETAPA2_POST = joinpath(E1_POST, "resultados", "run_20261204T030659601Z")

# Comprueba que ningún archivo existente al iniciar esta ejecución haya sido modificado o eliminado.
function comprobar_preservacion_post(folder)
    inventory = TOML.parsefile(joinpath(folder, "inventario_previo.toml"))
    differences = String[]
    # Incluye resultados anteriores, figuras, J1, configuración, modelo y fuentes originales F1.
    for (path, expected) in zip(inventory["paths"], inventory["sha256"])
        (!isfile(path) || bytes2hex(sha256(read(path))) != expected) && push!(differences, path)
    end
    return Dict("accepted" => isempty(differences), "checked_files" => length(inventory["paths"]),
                "changed_or_missing" => differences)
end

# Repite las simulaciones fijas usando sus integradores, contadores y comprobaciones originales.
function ejecutar_previa_fija(M, folder)
    before = M.verificar_preservacion()
    before["accepted"] || error("Falló la preservación previa: $before")
    data, data_j1 = M.cargar_f1(), M.cargar_j1_preservado()
    provider = M.comprobar_proveedores(data, data_j1)
    saved = TOML.parsefile(joinpath(ETAPA2_POST, "validacion.toml"))
    state_rows = split.(readlines(joinpath(ETAPA2_POST, "estados_finales.csv"))[2:end], ',')
    cases = []
    comparison = Dict{String,Any}("accepted" => true, "optimizer_used" => false,
        "saved_reference" => ETAPA2_POST, "comparison_tolerance" => 1e-10,
        "policies" => Dict{String,Any}())
    # No se busca un control: cada vector contiene diecisiete copias del valor fijo indicado.
    for (name, value) in (("u_menos1", -1.0), ("u_cero", 0.0), ("u_mas1", 1.0))
        println("Reproduciendo controles fijos después de reorganizar: ", name)
        U = fill(value, 17)
        replay = M.simular(U, data)
        repeated = M.simular(U, data)
        independent = M.simular_independiente(U, data_j1)
        validation = M.validar_politica(replay, repeated, independent, data, data_j1)
        old = saved["policies"][name]
        old_state = parse.(Float64, only(filter(row -> first(row) == name, state_rows))[2:end])
        errors = Dict("cost_error" => abs(replay.final[16] - old["J2"]),
            "vaccination_error" => abs(replay.final[14] - old["vaccinations_normalized"]),
            "event_error" => maximum(abs.(replay.final[9:13] - old["unweighted_epidemiological_events"])),
            "component_error" => maximum(abs.(collect(M.PESOS) .* replay.final[9:13] - old["weighted_epidemiological_costs"])),
            "penalty_error" => abs(replay.final[15] - old["penalty"]),
            "terminal_state_error" => maximum(abs.(replay.final[1:8] - old_state)))
        accepted = validation.accepted && maximum(values(errors)) <= 1e-10
        comparison["accepted"] &= accepted
        comparison["policies"][name] = Dict("accepted" => accepted, "errors" => errors,
            "J2" => replay.final[16], "vaccinations" => replay.final[14])
        push!(cases, (name=name, replay=replay, validation=validation))
        println(name, ": J2=", replay.final[16], "; diferencia máxima con etapa 2=", maximum(values(errors)))
    end
    reference = only(filter(case -> case.name == "u_cero", cases)).replay.final[16]
    comparison["reference_cost"] = reference
    comparison["reference_threshold"] = 6.118284656
    comparison["reference_tolerance"] = 1e-7
    comparison["accepted"] &= abs(reference - 6.118284656) <= 1e-7 && provider["accepted"]
    M.escribir_toml(joinpath(folder, "comparacion_previa.toml"), comparison)
    comparison["accepted"] || error("Las políticas fijas no coinciden: se detiene la optimización")
    destination = joinpath(folder, "controles_fijos")
    ispath(destination) && error("La salida ya existe; no se sobrescribe")
    mkdir(destination)
    report = M.guardar_resultados(destination, cases, data, provider, M.verificar_preservacion())
    return (carpeta=destination, informe=report, casos=cases, datos=data)
end

length(ARGS) == 2 || error("Uso: ejecutar_post_reorganizacion.jl configuracion|fijos|optimizar carpeta_nueva")
const MODO_POST = ARGS[1]
const CARPETA_POST = abspath(ARGS[2])
isfile(joinpath(CARPETA_POST, "inventario_previo.toml")) || error("Falta el inventario previo")
comprobar_preservacion_post(CARPETA_POST)["accepted"] || error("Cambió un archivo protegido")

if MODO_POST == "configuracion"
    source_path = joinpath(TR4_POST, "organizacion", "validar_organizacion.jl")
    code = read(source_path, String)
    original_output = "destination = joinpath(AUDITORIA_VALIDACION, \"validacion_configuraciones_julia.toml\")"
    occursin(original_output, code) || error("No se reconoce la salida del validador existente")
    destination = joinpath(CARPETA_POST, "configuracion_validada.toml")
    ispath(destination) && error("La salida ya existe")
    # Solo redirige el informe en memoria: no edita el validador ni su informe histórico.
    code = replace(code, original_output => "destination = " * repr(destination))
    code = replace(code, "const TR4_VALIDACION = normpath(joinpath(@__DIR__, \"..\"))" =>
        "const TR4_VALIDACION = " * repr(TR4_POST))
    empty!(ARGS)
    push!(ARGS, AUDITORIA_POST)
    Base.include_string(Main, code, source_path)
elseif MODO_POST == "fijos"
    config = TOML.parsefile(joinpath(CARPETA_POST, "configuracion_validada.toml"))
    config["accepted"] || error("La configuración no está validada")
    source_path = joinpath(E1_POST, "ejecutar_validacion.jl")
    code = read(source_path, String)
    # Reutiliza literalmente las pruebas originales; únicamente cambia la carpeta de escritura.
    code = replace(code, "include(\"j2_controles_fijos.jl\")" =>
        "include(" * repr(joinpath(E1_POST, "j2_controles_fijos.jl")) * ")")
    code = replace(code, "result = ejecutar_validacion()" =>
        "result = ejecutar_previa_fija(Tr4J2E1, CARPETA_POST)")
    Base.include_string(Main, code, source_path)
elseif MODO_POST == "optimizar"
    config = TOML.parsefile(joinpath(CARPETA_POST, "configuracion_validada.toml"))
    fixed = TOML.parsefile(joinpath(CARPETA_POST, "controles_fijos", "validacion.toml"))
    comparison = TOML.parsefile(joinpath(CARPETA_POST, "comparacion_previa.toml"))
    config["accepted"] && fixed["accepted"] && comparison["accepted"] ||
        error("No se permite optimizar: faltan validaciones previas aceptadas")
    # Ejecuta el punto de entrada existente, sin duplicar formulación, discretización ni opciones de Ipopt.
    include(joinpath(@__DIR__, "ejecutar_optimizacion.jl"))
    preservation = comprobar_preservacion_post(CARPETA_POST)
    metadata = Dict("accepted" => result.report["accepted"] && preservation["accepted"],
        "first_optimization_after_reorganization" => true, "configuration_prevalidated" => true,
        "fixed_policies_reproduced" => true, "optimization_folder" => result.folder,
        "figure_paths" => result.report["figure_paths"], "preservation" => preservation,
        "entry_point" => joinpath(@__DIR__, "ejecutar_optimizacion.jl"),
        "prevalidation_folder" => CARPETA_POST, "global_optimality_claimed" => false)
    output = joinpath(CARPETA_POST, "primera_optimizacion_post_reorganizacion.toml")
    ispath(output) && error("La salida ya existe")
    open(output, "w") do io
        TOML.print(io, metadata; sorted=true)
    end
    metadata["accepted"] || error("La ejecución no satisface la aceptación y preservación")
    println("Manifiesto posterior a reorganización: ", output)
else
    error("Modo no reconocido: $MODO_POST")
end

@testset "Preservación de todos los archivos anteriores a esta ejecución" begin
    @test comprobar_preservacion_post(CARPETA_POST)["accepted"]
end
