# Escribe tablas numéricas simples para revisar tasas, estados y costos sin paquetes adicionales.
function guardar_csv(path,header,rows)
    open(path,"w") do io
        println(io,join(header,","))
        # Recorre las filas ya calculadas y conserva la representación numérica completa.
        for row in rows
            println(io,join(row,","))
        end
    end
end

# Exporta la solución y su auditoría, conservando una copia exacta de la historia original.
function exportar_resultados(sol,U,replay,validation,data,cfg,folder)
    years = collect(años_control(cfg))
    rate_rows = Any[]
    # Recupera las coberturas con la transformación inversa, sin imponerlas como controles adicionales.
    for (i,year) in enumerate(years)
        w = data.demographic[year-2016+1]["w_f"]
        push!(rate_rows,(year,U[i],tasa_a_cobertura(U[i],w,cfg.T_v),
                        cobertura_a_tasa(cfg.c_max,w,cfg.T_v),w))
    end
    guardar_csv(joinpath(folder,"control_anual.csv"),
                ["year","u","coverage_nominal","u_max","w_f"],rate_rows)
    head = ["t","year",String.(COMPARTIMENTOS)...,"z"]
    rows = [(replay.t[i],2016+replay.t[i],replay.x[i,:]...) for i in eachindex(replay.t)] # Reintegración validada.
    guardar_csv(joinpath(folder,"trayectoria_controlada.csv"),head,rows)
    grid = collect((cfg.año_inicio-2016.):(cfg.año_terminal-2016.))
    direct_rows = [(t,2016+t,OptimalControl.state(sol)(t)...) for t in grid] # Nodos reales del método directo.
    guardar_csv(joinpath(folder,"nodos_metodo_directo.csv"),head,direct_rows)
    # Copia los bytes originales para demostrar que el periodo histórico permanece intacto.
    cp(data.raw["source_history"],joinpath(folder,"historico_original.csv"))
    parts = validation["cost_components"]
    guardar_csv(joinpath(folder,"contribuciones_costo.csv"),["component","value"],
        [(name,parts[name]) for name in ("HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion")])
    indicator_names = ("HPV_f","HPV_m","LSIL","HSIL","CC")
    indicator_weights = (cfg.pesos.A_If,cfg.pesos.A_Im,cfg.pesos.A_L,cfg.pesos.A_H,cfg.pesos.A_C)
    # Recupera acumulados de flujos normalizados a partir de la cuadratura independiente.
    accumulated = [(name,parts[name]/weight) for (name,weight) in zip(indicator_names,indicator_weights)]
    guardar_csv(joinpath(folder,"incidencias_acumuladas.csv"),["indicator","normalized_accumulated"],accumulated)
    config_report = Dict("source_configuration"=>data.raw["source_configuration"],
        "source_history"=>data.raw["source_history"],"año_inicio"=>cfg.año_inicio,
        "año_terminal"=>cfg.año_terminal,"t0"=>first(grid),"tf"=>last(grid),
        "state_initial"=>estado_inicio(data,cfg),"z_initial"=>0.,"c_max"=>cfg.c_max,
        "T_v"=>cfg.T_v,"weights"=>Dict(string(k)=>v for (k,v) in pairs(cfg.pesos)),
        "weights_status"=>"exploratorios; no calibrados estadística, económica ni clínicamente",
        "epidemiology_policy"=>"bloques históricos F1 hasta 2023; último bloque constante desde 2024",
        "trajectory_status"=>cfg.año_inicio<2024 ? "contrafactual controlado; no histórico observado" : "intervención prospectiva desde el histórico F1",
        "initial_state_source"=>cfg.año_inicio==2016 ? data.raw["state_2016_source"] : data.raw["source_history"],
        "demography_policy"=>"CONAPO anual; constantes mC/mCAs/muC de F1",
        "annual_demography_interpolation"=>"lineal; nodo 2040 constante hasta cerrar 2040",
        "demography_mode"=>"constant_population_differentiated",
        "disc_method"=>string(cfg.esquema),"control_degrees_of_freedom"=>length(U),
        "control_interpolation"=>"constante por año; nunca lineal",
        "solver"=>"Ipopt/adnlp","ad_backend"=>string(cfg.backend_ad),"ipopt_tol"=>cfg.tolerancia_ipopt,
        "ipopt_max_iter"=>cfg.iteraciones_maximas,"ipopt_bound_relax_factor"=>0.,
        "julia_version"=>string(VERSION),"OptimalControl_version"=>string(Base.pkgversion(OptimalControl)),
        "frozen"=>Dict(string(k)=>v for (k,v) in pairs(data.frozen)))
    open(joinpath(folder,"configuracion.toml"),"w") do io
        TOML.print(io,config_report;sorted=true)
    end
    open(joinpath(folder,"validacion.toml"),"w") do io
        TOML.print(io,validation;sorted=true)
    end
    return folder
end

# Registra los archivos ejecutables y los datos exactos necesarios para reproducir cada resultado.
function registrar_fuentes(folder,data,cfg)
    names = ["f0_f1.jl","configuracion_control.jl","tr4_control_directo.jl",
             "graficar_control.jl","discretizacion_control.jl","validacion_control.jl","resultados_control.jl"]
    paths = [joinpath(@__DIR__,n) for n in names] # Código de esta versión del problema.
    hashes = [bytes2hex(sha256(read(p))) for p in paths] # Huellas sin modificar los archivos.
    cp(cfg.instantanea,joinpath(folder,"datos_control_f1.toml"))
    metadata = Dict("code_paths"=>paths,"code_sha256"=>hashes,
        "input_snapshot_sha256"=>bytes2hex(sha256(read(cfg.instantanea))),
        "independent_integrator"=>"Vern9(lazy=false)",
        "independent_rtol"=>cfg.rtol_integracion,"independent_atol"=>cfg.atol_integracion,
        "simpson_subintervals_per_year"=>cfg.muestras_por_año,
        "initial_control_fraction"=>cfg.fraccion_inicial,
        "CTDirect_version"=>string(Base.pkgversion(OptimalControl.CTDirect)),
        "original_sources_unchanged"=>verificar_fuentes(data))
    open(joinpath(folder,"manifiesto_fuentes.toml"),"w") do io
        TOML.print(io,metadata;sorted=true)
    end
    return nothing
end


# Escribe un informe nuevo y rechaza la sobrescritura de cualquier archivo previo.
function escribir_toml(path, contenido)
    ispath(path) && error("Se rechaza sobrescribir " * path)
    open(path, "w") do io
        TOML.print(io, contenido; sorted=true)
    end
end

# Prepara rutas locales hacia las copias archivadas sin alterar sus números ni sus hashes.
function preparar_ejecucion(seleccion; optimizar=false, carpeta=nothing)
    verificar_experimento(seleccion)
    sello = Dates.format(Dates.now(Dates.UTC), "yyyymmddTHHMMSSsss") * "Z"
    nombre = (optimizar ? "run_" : "verificacion_") * string(seleccion.id) * "_" * sello
    folder = carpeta === nothing ? joinpath(@__DIR__, "resultados", nombre) : abspath(carpeta)
    protegida = normpath(joinpath(@__DIR__, "experimentos"))
    startswith(lowercase(normpath(folder)) * "\\", lowercase(protegida) * "\\") &&
        error("Las salidas nuevas no pueden guardarse dentro de experimentos")
    ispath(folder) && error("La carpeta de salida ya existe: " * folder)
    mkpath(folder)
    raw = TOML.parsefile(joinpath(seleccion.raiz,"configuracion","datos_control_f1_original.toml"))
    mapping = TOML.parsefile(joinpath(seleccion.raiz,"configuracion","rutas_fuentes.toml"))
    paths = Dict(a=>normpath(joinpath(seleccion.raiz,"configuracion",b))
        for (a,b) in zip(mapping["paths"],mapping["copies"]))
    raw["source_configuration"] = paths[raw["source_configuration"]]
    raw["source_history"] = paths[raw["source_history"]]
    raw["provenance"]["paths"] = [paths[p] for p in raw["provenance"]["paths"]]
    if haskey(raw,"state_2016_source")
        raw["state_2016_source"] = paths[raw["state_2016_source"]]
    end
    entry = joinpath(folder,"entrada_runtime.toml")
    escribir_toml(entry,raw)
    cfg = configuracion_perfil(seleccion.perfil,entry)
    data = cargar_datos(cfg)
    estado_inicio(data,cfg) == seleccion.perfil["state_initial"] || error("Condición inicial distinta del perfil")
    length(años_control(cfg)) == seleccion.perfil["annual_controls"] || error("Número de controles incorrecto")
    registrar_fuentes(folder,data,cfg)
    escribir_toml(joinpath(folder,"manifiesto_pre_ejecucion.toml"), Dict(
        "experiment"=>string(seleccion.id), "optimizer_requested"=>optimizar,
        "reference_results"=>seleccion.referencia, "subintervals_per_year"=>seleccion.subintervalos_por_año,
        "profile"=>seleccion.perfil, "julia_version"=>string(VERSION),
        "Project_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"..","Project.toml")))),
        "Manifest_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"..","Manifest.toml"))))))
    return (seleccion=seleccion, datos=data, cfg=cfg, folder=folder, optimizar=optimizar)
end

# Guarda la solución nueva y los detalles de la reducción sin tocar resultados históricos.
function guardar_ejecucion(contexto, resultado, replay, validation; generar_figuras=true)
    cfg, data, folder = contexto.cfg, contexto.datos, contexto.folder
    exportar_resultados(resultado.solution,resultado.U,replay,validation,data,cfg,folder)
    guardar_csv(joinpath(folder,"nodos_malla.csv"), ["t","year",String.(COMPARTIMENTOS)...,"z"],
        [(resultado.T[i],2016+resultado.T[i],resultado.X[i,:]...) for i in eachindex(resultado.T)])
    if resultado.stats !== nothing
        stats, disc = resultado.stats, resultado.discretizacion
        guardar_csv(joinpath(folder,"variables_nlp_reducido.csv"), ["index","value","lower","upper"],
            [(i,stats.solution[i],disc.nlp.meta.lvar[i],disc.nlp.meta.uvar[i]) for i in eachindex(stats.solution)])
        guardar_csv(joinpath(folder,"multiplicadores_restricciones.csv"), ["index","multiplier"],
            [(i,stats.multipliers[i]) for i in eachindex(stats.multipliers)])
        guardar_csv(joinpath(folder,"mapa_variables.csv"), ["full_index","reduced_index","control_year"],
            [(i,disc.reduction.map[i],disc.reduction.year_at[i]==0 ? 0 :
                cfg.año_inicio-1+disc.reduction.year_at[i]) for i in eachindex(resultado.full)])
    end
    validation["accepted"] && generar_figuras &&
        graficar_resultados(resultado.U,replay,validation,data,cfg,basename(folder))
    verificar_fuentes(data)
    verificar_experimento(contexto.seleccion)
    validation["accepted"] || error("La solución no fue aceptada: " * folder)
    return folder
end
