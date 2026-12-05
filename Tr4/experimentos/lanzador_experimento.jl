using TOML, SHA, Dates
# Localiza el núcleo tanto en una copia de experimento como en la plantilla compartida.
include(isfile(joinpath(@__DIR__, "tr4_control_directo.jl")) ?
    joinpath(@__DIR__, "tr4_control_directo.jl") : joinpath(@__DIR__, "..", "tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const Q = C.Tr4Configuracion
const P = C.Plots

# Calcula huellas antes y después de ejecutar para detectar cualquier edición silenciosa.
huella(path) = bytes2hex(sha256(read(path)))

# Guarda metadatos nuevos sin reemplazar manifiestos de ejecuciones anteriores.
function escribir_toml(path,payload)
    isfile(path) && error("Se rechaza sobrescribir "*path)
    open(path,"w") do io
        TOML.print(io,payload;sorted=true)
    end
end

# Comprueba las copias congeladas de código, entorno, perfil y fuentes científicas.
function verificar_archivo(root)
    tab = TOML.parsefile(joinpath(root,"configuracion","huellas_archivo.toml"))
    # Recorre cada archivo protegido del experimento, con rutas relativas portables.
    for (name,expected) in zip(tab["paths"],tab["sha256"])
        huella(joinpath(root,name)) == expected || error("Cambió el archivo congelado: "*name)
    end
    return true
end

# Sustituye solamente rutas en una entrada de ejecución; conserva intacta la instantánea original.
function preparar_entrada(root,folder)
    raw = TOML.parsefile(joinpath(root,"configuracion","datos_control_f1_original.toml"))
    mapping = TOML.parsefile(joinpath(root,"configuracion","rutas_fuentes.toml"))
    paths = Dict(a=>normpath(joinpath(root,"configuracion",b)) for (a,b) in zip(mapping["paths"],mapping["copies"]))
    raw["source_configuration"] = paths[raw["source_configuration"]]
    raw["source_history"] = paths[raw["source_history"]]
    raw["provenance"]["paths"] = [paths[p] for p in raw["provenance"]["paths"]]
    if haskey(raw,"state_2016_source")
        raw["state_2016_source"] = paths[raw["state_2016_source"]]
    end
    file = joinpath(folder,"entrada_runtime.toml")
    escribir_toml(file,raw)
    return file
end

# Construye la misma configuración numérica y científica desde el perfil preservado.
function configuracion_perfil(profile,entry)
    n,w = profile["numerical"],profile["weights"]
    pesos = (A_If=w["A_If"],A_Im=w["A_Im"],B=w["B"],A_L=w["A_L"],A_H=w["A_H"],A_C=w["A_C"])
    return C.ConfiguracionControl(año_inicio=profile["start_year"],año_terminal=profile["terminal_year"],
        c_max=profile["c_max"],T_v=profile["T_v"],pesos=pesos,esquema=Symbol(n["disc_method"]),
        backend_ad=Symbol(n["ad_backend"]),tolerancia_ipopt=n["ipopt_tol"],
        iteraciones_maximas=n["ipopt_max_iter"],fraccion_inicial=n["initial_control_fraction"],
        rtol_integracion=n["independent_rtol"],atol_integracion=n["independent_atol"],
        muestras_por_año=n["samples_per_year"],tolerancia_estado=n["state_tolerance"],
        tolerancia_no_negatividad=n["nonnegative_tolerance"],tolerancia_poblacion=n["population_tolerance"],
        tolerancia_costo_absoluta=n["absolute_cost_tolerance"],tolerancia_costo_relativa=n["relative_cost_tolerance"],
        instantanea=entry)
end

# Registra las versiones efectivas sin actualizar ni resolver dependencias.
function versiones()
    return Dict("Julia"=>string(VERSION),"OptimalControl"=>string(Base.pkgversion(C.OptimalControl)),
        "CTDirect"=>string(Base.pkgversion(C.OptimalControl.CTDirect)),
        "NLPModelsIpopt"=>string(Base.pkgversion(C.NLPModelsIpopt)),
        "OrdinaryDiffEq"=>string(Base.pkgversion(C.OrdinaryDiffEq)),
        "Plots"=>string(Base.pkgversion(P)))
end

# Exporta las tres figuras solicitadas a la carpeta independiente de esta ejecución.
function figuras_experimento(U,replay,validation,data,cfg,destination)
    mkpath(destination)
    years = collect(Q.años_control(cfg))
    w = [data.demographic[y-2015]["w_f"] for y in years]
    coverage = Q.tasa_a_cobertura.(U,w,cfg.T_v) # Inversa de u=-log(1-w*c)/Tv.
    upper = Q.cobertura_a_tasa.(cfg.c_max,w,cfg.T_v)
    endpoints = collect(cfg.año_inicio:cfg.año_terminal)
    label = validation["accepted"] ? "Candidato validado" : "Candidato NO aceptado"
    a = P.plot(endpoints,[U;U[end]];seriestype=:steppost,label=label,
        xlabel="Año",ylabel="Tasa efectiva (año⁻¹)")
    P.plot!(a,endpoints,[upper;upper[end]];seriestype=:steppost,label="Límite",linestyle=:dash)
    b = P.plot(endpoints,100 .* [coverage;coverage[end]];seriestype=:steppost,
        label="Cobertura nominal",xlabel="Año",ylabel="Cobertura (%)")
    P.savefig(P.plot(a,b;layout=(2,1),size=(1000,750)),joinpath(destination,"control_anual.png"))
    panels = Any[]
    # Representa los ocho estados normalizados sin alterar su escala ni su orden.
    for (i,name) in enumerate(C.Tr4F0F1.COMPARTIMENTOS)
        p = P.plot(2016 .+ replay.t,replay.x[:,i];label=String(name),xlabel="Año",ylabel="Estado normalizado")
        if cfg.año_inicio < 2024
            P.vspan!(p,[2016,2024];alpha=.08,label="Periodo contrafactual 2016–2023")
        end
        push!(panels,p)
    end
    P.savefig(P.plot(panels...;layout=(4,2),size=(1150,1200)),joinpath(destination,"estados_epidemiologicos.png"))
    names = ["HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion"]
    parts = [validation["cost_components"][name] for name in names]
    P.savefig(P.bar(names,parts;label=false,ylabel="Contribución al costo",
        title=label*" — pesos exploratorios",size=(1000,500)),joinpath(destination,"contribuciones_costo.png"))
    return destination
end

# Ejecuta un perfil inmutable en una carpeta nueva; nunca invoca la optimización original de E1.
function ejecutar_experimento(root;ejecutar=false)
    verificar_archivo(root)
    profile = TOML.parsefile(joinpath(root,"configuracion","perfil.toml"))
    environment_path = isfile(joinpath(@__DIR__, "Manifest.toml")) ? joinpath(@__DIR__, "Manifest.toml") :
        joinpath(@__DIR__, "..", "..", "Manifest.toml")
    environment = TOML.parsefile(environment_path)
    string(VERSION) == environment["julia_version"] || error("La versión de Julia difiere del entorno preservado")
    stamp = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    folder = joinpath(root,"resultados",(ejecutar ? "run_" : "revision_")*stamp)
    ispath(folder) && error("Ya existe la carpeta de salida")
    mkpath(folder)
    entry = preparar_entrada(root,folder)
    cfg = configuracion_perfil(profile,entry)
    data = C.cargar_datos(cfg)
    Q.estado_inicio(data,cfg) == profile["state_initial"] || error("Condición inicial distinta del perfil")
    length(Q.años_control(cfg)) == profile["annual_controls"] || error("Número de controles incorrecto")
    before = TOML.parsefile(joinpath(root,"configuracion","huellas_archivo.toml"))
    metadata = Dict("experiment_id"=>profile["experiment_id"],"run_id"=>basename(folder),
        "execution_time_utc"=>stamp,"profile"=>profile,"environment"=>versiones(),
        "dependency_lock"=>environment,"frozen_before_execution"=>true,
        "archive_paths"=>before["paths"],"archive_sha256"=>before["sha256"],
        "archive_hash_manifest_sha256"=>huella(joinpath(root,"configuracion","huellas_archivo.toml")),
        "runtime_snapshot_sha256"=>huella(entry),"results_path"=>folder,
        "initial_state_source"=>profile["initial_state_source"],
        "runtime_changes"=>"Solo rutas de las fuentes; no se cambian números",
        "global_optimality_claimed"=>false)
    escribir_toml(joinpath(folder,"manifiesto_pre_ejecucion.toml"),metadata)
    if !ejecutar
        metadata["validation_only"] = true
        metadata["archive_unchanged"] = verificar_archivo(root)
        escribir_toml(joinpath(folder,"manifiesto_ejecucion.toml"),metadata)
        println("Perfil y fuentes verificados sin optimizar: ",folder)
        return nothing
    end
    ocp = C.construir_problema(data,cfg)
    grid = collect(profile["t0"]:1.:profile["tf"])
    U0 = [cfg.fraccion_inicial*Q.limite_control(t,data,cfg) for t in grid[1:end-1]]
    init = C.construir_inicializacion(U0,data,cfg) # Semilla numérica con el mismo criterio de E1.
    # Registra también la salida nativa de Ipopt, incluida su terminación y residuos.
    sol = open(joinpath(folder,"ipopt.log"),"w") do io
        redirect_stdio(stdout=io,stderr=io) do
            println(profile["experiment_id"],": ",profile["annual_controls"]," controles anuales independientes")
            C.OptimalControl.solve(ocp,:adnlp,:ipopt;time_grid=grid,disc_method=cfg.esquema,
                init=init,adnlp_backend=cfg.backend_ad,tol=cfg.tolerancia_ipopt,
                max_iter=cfg.iteraciones_maximas,print_level=cfg.nivel_impresion,bound_relax_factor=0.)
        end
    end
    # Recupera valores nodales; no utiliza la interpolación lineal pública como política de control.
    U = [C.escalar(C.OptimalControl.control(sol)(t)) for t in grid[1:end-1]]
    replay = C.reintegrar(U,data,cfg)
    validation = C.validar_solucion(sol,U,replay,data,cfg) # Mismas tolerancias estrictas de E1.
    C.exportar_resultados(sol,U,replay,validation,data,cfg,folder)
    C.registrar_fuentes(folder,data,cfg)
    destination = joinpath(root,"figuras",basename(folder))
    figuras_experimento(U,replay,validation,data,cfg,destination)
    metadata["figures_path"] = destination
    metadata["accepted"] = validation["accepted"]
    metadata["optimizer_status"] = validation["optimizer_status"]
    metadata["archive_unchanged"] = verificar_archivo(root)
    metadata["source_hashes_unchanged"] = Q.verificar_fuentes(data)
    metadata["result_files"] = sort([joinpath(folder,n) for n in readdir(folder) if isfile(joinpath(folder,n))])
    metadata["result_sha256"] = huella.(metadata["result_files"])
    metadata["figure_files"] = sort(readdir(destination;join=true))
    metadata["figure_sha256"] = huella.(metadata["figure_files"])
    escribir_toml(joinpath(folder,"manifiesto_ejecucion.toml"),metadata)
    println("Ejecución guardada: ",folder)
    println("Aceptada: ",validation["accepted"],"; estado Ipopt: ",validation["optimizer_status"])
    println("Mayer: ",validation["mayer_terminal_z"],"; error de estados: ",validation["max_state_reintegration_error"])
    validation["accepted"] || error("Se detiene la aceptación: no se satisfacen las validaciones originales; no se modificaron tolerancias")
    return folder
end

# Selecciona validación sin optimizar por defecto y exige una opción explícita para resolver.
if abspath(PROGRAM_FILE) == @__FILE__
    root = length(ARGS) >= 1 ? abspath(ARGS[1]) : dirname(@__DIR__)
    ejecutar = length(ARGS) >= 2 && ARGS[2] == "--ejecutar"
    ejecutar_experimento(root;ejecutar=ejecutar)
end

