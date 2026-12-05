module Tr4ControlDirecto

using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, TOML, SHA, Dates
include("f0_f1.jl")
using .Tr4F0F1
include("configuracion_control.jl")
using .Tr4Configuracion

export ConfiguracionControl, cargar_datos, construir_problema, resolver_control,
       flujos_nuevos, componentes_costo, dinamica_mayer, control_anual, reintegrar,
       validar_solucion

# Recupera un escalar de las interfaces que pueden devolver vectores de dimensión uno.
escalar(v) = v isa Number ? v : only(v)

# Selecciona la única tasa anual del intervalo sin interpolarla entre años.
control_anual(t,U,cfg) = U[indice_anual(t,cfg)]

# Calcula flujos de nuevos casos con las mismas fuerzas de infección y normalización de Tr4.
function flujos_nuevos(t,x,data;annual_year=nothing)
    q = tasas_control(t,data;annual_year=annual_year)
    Sf,Vf,If,L,H,Cf,Sm,Im = x
    Nf, Nm = Sf+Vf+If+L+H+Cf, Sm+Im
    lambda_f = q.beta_f*(Im/max(Nm,eps(Float64))) # Transmisión hacia mujeres, protección original.
    lambda_m = q.beta_m*((If+L+H)/max(Nf,eps(Float64))) # CC queda fuera del numerador infectante.
    return (q_If=lambda_f*(Sf+(1-q.eV)*Vf), q_Im=lambda_m*Sm,
            q_L=q.PL*If, q_H=q.PH*L, q_C=q.PrC*H)
end

# Separa las seis contribuciones del costo para estudiar la prioridad efectiva obtenida.
function componentes_costo(t,x,u,data,cfg;annual_year=nothing)
    f = flujos_nuevos(t,x,data;annual_year=annual_year)
    year = annual_year === nothing ? cfg.año_inicio+indice_anual(t,cfg)-1 : annual_year
    w = data.demographic[year-2016+1]["w_f"]
    u_max = cobertura_a_tasa(cfg.c_max,w,cfg.T_v) # La tasa ya incorpora el peso; no se pondera u*Sf otra vez.
    A = cfg.pesos
    return [A.A_If*f.q_If, A.A_Im*f.q_Im, A.A_L*f.q_L,
            A.A_H*f.q_H, A.A_C*f.q_C, (A.B/2)*(u/u_max)^2]
end

# Agrega únicamente z'=L al campo validado de ocho estados, sin reescribir sus ecuaciones.
function dinamica_mayer(t,y,u,data,cfg;annual_year=nothing)
    x = view(y,1:8)
    p = parametros_control(data;annual_year=annual_year)
    dx = tr4_rhs_controlado(t,x,p,escalar(u))
    L = sum(componentes_costo(t,x,escalar(u),data,cfg;annual_year=annual_year))
    return vcat(dx,L) # Los flujos siguen normalizados; no se multiplican por 100,000.
end

# Reintegra año por año con control fijo, respetando el proveedor izquierdo al cerrar cada intervalo.
function reintegrar(U,data,cfg;x0=estado_inicio(data,cfg))
    length(U) == length(años_control(cfg)) || error("Se requiere una tasa por año")
    state = vcat(x0,0.) # Condición inicial de Mayer: z(t0)=0.
    segments = Any[]
    times = Float64[]
    states = Vector{Float64}[]
    boundary = Vector{Float64}[copy(state)]
    # Recorre años completos y transmite todos los estados, incluido z, al siguiente intervalo.
    for (i,year) in enumerate(años_control(cfg))
        a,b = year-2016.,year-2015.
        rhs = (y,p,t) -> dinamica_mayer(t,y,U[i],data,cfg;annual_year=year) # u fijo en todo este año.
        problem = ODEProblem(rhs,state,(a,b))
        sol = OrdinaryDiffEq.solve(problem,Vern9(lazy=false);reltol=cfg.rtol_integracion,
            abstol=cfg.atol_integracion,dense=true,save_everystep=true)
        occursin("Success",string(sol.retcode)) || error("Falló la reintegración independiente")
        push!(segments,sol)
        sample_times = collect(range(a,b;length=cfg.muestras_por_año+1)) # Muestrea la salida densa válida.
        # Guarda una sola fila en cada frontera anual para conservar continuidad temporal.
        for k in (i == 1 ? 1 : 2):length(sample_times)
            push!(times,sample_times[k])
            push!(states,copy(sol(sample_times[k])))
        end
        state = copy(sol.u[end])
        push!(boundary,state)
    end
    return (segments=segments,t=times,x=reduce(vcat,permutedims.(states)),
            boundary=reduce(vcat,permutedims.(boundary)))
end

# Evalúa la trayectoria de inicialización sin cambiar el calendario de los proveedores.
function valor_reintegrado(t,replay,cfg)
    i = indice_anual(t,cfg)
    return replay.segments[i](t)
end

# Construye la semilla numérica; CTModels prueba t=0 aunque el intervalo real empiece en t=8.
function construir_inicializacion(U0,data,cfg)
    replay = reintegrar(U0,data,cfg)
    t0,tf = cfg.año_inicio-2016.,cfg.año_terminal-2016.
    initial_state = t -> valor_reintegrado(clamp(t,t0,tf),replay,cfg) # Acota solo el sondeo de la semilla.
    initial_control = t -> control_anual(clamp(t,t0,tf),U0,cfg)
    return (state=initial_state,control=initial_control)
end

# Declara Mayer, restricciones y dinámica siguiendo la organización del ejemplo Goddard.
function construir_problema(data,cfg=ConfiguracionControl();estado_explicito=nothing)
    t0,tf = cfg.año_inicio-2016.,cfg.año_terminal-2016.
    initial = vcat(estado_inicio(data,cfg;estado_explicito=estado_explicito),0.)
    rhs = (tt,xx,uu) -> dinamica_mayer(tt,xx,uu,data,cfg) # Utiliza exclusivamente vacunación femenina.
    bound = tt -> limite_control(tt,data,cfg)
    ocp = @def begin
        t ∈ [t0,tf], time
        x = (Sf,Vf,If,L,H,Cf,Sm,Im,z) ∈ R^9, state
        u ∈ R, control
        x(t0) == initial
        Sf(t) ≥ 0
        Vf(t) ≥ 0
        If(t) ≥ 0
        L(t) ≥ 0
        H(t) ≥ 0
        Cf(t) ≥ 0
        Sm(t) ≥ 0
        Im(t) ≥ 0
        u(t) ≥ 0
        u(t)-bound(t) ≤ 0
        ẋ(t) == rhs(t,x(t),u(t))
        z(tf) → min
    end
    # No añade Nf=1 ni Nm=1 como igualdades redundantes; se verifican numéricamente.
    return ocp
end

include(joinpath("pruebas","validar_solucion_control.jl"))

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
             "graficar_control.jl",joinpath("pruebas","validar_solucion_control.jl")]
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

# Resuelve una única discretización anual y acepta la solución solo si pasa la auditoría independiente.
function resolver_control(cfg=ConfiguracionControl();generar_figuras=true)
    data = cargar_datos(cfg)
    ocp = construir_problema(data,cfg)
    grid = collect((cfg.año_inicio-2016.):(cfg.año_terminal-2016.))
    U0 = [cfg.fraccion_inicial*limite_control(t,data,cfg) for t in grid[1:end-1]] # Solo una semilla numérica.
    init = construir_inicializacion(U0,data,cfg)
    println("Tr4: Mayer, ",length(U0)," tasas anuales, F1 recalibrado; inicio ",cfg.año_inicio)
    sol = OptimalControl.solve(ocp,:adnlp,:ipopt;time_grid=grid,
        disc_method=cfg.esquema,init=init,adnlp_backend=cfg.backend_ad,
        tol=cfg.tolerancia_ipopt,max_iter=cfg.iteraciones_maximas,
        print_level=cfg.nivel_impresion,bound_relax_factor=0.)
    # Lee valores nodales originales; la función interpolada pública no define la política anual.
    U = [escalar(OptimalControl.control(sol)(t)) for t in grid[1:end-1]]
    replay = reintegrar(U,data,cfg)
    validation = validar_solucion(sol,U,replay,data,cfg)
    stamp = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    folder = joinpath(@__DIR__,"resultados","run_"*stamp)
    mkpath(folder)
    exportar_resultados(sol,U,replay,validation,data,cfg,folder)
    verificar_fuentes(data)
    registrar_fuentes(folder,data,cfg)
    if validation["accepted"]
        if generar_figuras
            graficar_resultados(U,replay,validation,data,cfg,basename(folder))
        end
        println("Solución exploratoria aceptada: ",folder)
    else
        error("La solución no fue aceptada; consultar "*joinpath(folder,"validacion.toml"))
    end
    return (solution=sol,U=U,replay=replay,validation=validation,folder=folder)
end

include("graficar_control.jl")

end # module

# Ejecuta la configuración del adjunto solo al invocar este archivo como programa principal.
if abspath(PROGRAM_FILE) == @__FILE__
    Tr4ControlDirecto.resolver_control()
end

