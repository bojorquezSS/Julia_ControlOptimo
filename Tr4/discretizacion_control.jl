using SparseArrays, LinearAlgebra

# Conserva las interfaces numéricas de las versiones fijadas en Manifest.toml.
const CD = OptimalControl.CTDirect
const CM = OptimalControl.CTModels
const NM = CD.NLPModels
const AD = Base.get_extension(CD, :CTDirectExtADNLP).ADNLPModels

# Recupera un escalar de las interfaces que pueden devolver vectores de dimensión uno.
escalar(v) = v isa Number ? v : only(v)

# Selecciona la única tasa anual del intervalo sin interpolarla entre años.
control_anual(t,U,cfg) = U[indice_anual(t,cfg)]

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

# Identifica los controles repetidos con una sola variable por año y deja libres todos los estados y etapas.
function mapa_anual(docp,k)
    n = docp.dim_NLP_variables
    docp.time.steps % k == 0 || error("Malla anual incompleta")
    n_años = div(docp.time.steps, k)
    year_at = zeros(Int,n)
    indices = collect(1:n)
    # Asocia cada posición de control del NLP completo con su año mediante índices enteros.
    for i in 1:docp.time.steps
        position = only(CD.get_OCP_control_at_time_step(indices,docp,i))
        year_at[position] = div(i-1,k)+1
    end
    map, representatives, annual = zeros(Int,n),Int[],zeros(Int,n_años)
    # Conserva una variable por estado/etapa y reutiliza el índice de la tasa anual compartida.
    for j in 1:n
        year = year_at[j]
        if year == 0 || annual[year] == 0
            push!(representatives,j)
            map[j] = length(representatives)
            year > 0 && (annual[year]=map[j])
        else
            map[j] = annual[year]
        end
    end
    length(unique(annual)) == n_años || error("No se obtuvieron los controles anuales independientes")
    return (map=map,representatives=representatives,annual=annual,year_at=year_at)
end

# Transforma los patrones dispersos mediante x_completo=P*x_reducido, sin aproximar derivadas.
function patrones_reducidos(docp,reduction)
    map = reduction.map
    n = length(reduction.representatives)
    r,c,_ = findnz(CD.DOCP_Jacobian_pattern(docp))
    J = sparse(r,map[c],ones(Int,length(r)),docp.dim_NLP_constraints,n) .!= 0
    r,c,_ = findnz(CD.DOCP_Hessian_pattern(docp))
    H = sparse(map[r],map[c],ones(Int,length(r)),n,n) .!= 0
    return J,H
end

# Construye el mismo NLP de colocación sobre el subespacio de controles anuales constantes.
function reducir_nlp(docp,k)
    reduction = mapa_anual(docp,k)
    map,rep = reduction.map,reduction.representatives
    f = w -> CD.DOCP_objective(w[map],docp)
    cons! = (out,w) -> CD.DOCP_constraints!(out,w[map],docp)
    x0 = copy(docp.nlp.meta.x0[rep])
    lower,upper = fill(-Inf,length(rep)),fill(Inf,length(rep))
    # Intersecta las cotas de posiciones identificadas; no cambia las restricciones originales.
    for j in eachindex(map)
        lower[map[j]] = max(lower[map[j]],docp.bounds.var_l[j])
        upper[map[j]] = min(upper[map[j]],docp.bounds.var_u[j])
    end
    J,H = patrones_reducidos(docp,reduction)
    m,n = docp.dim_NLP_constraints,length(rep)
    jb = AD.SparseADJacobian(n,f,m,cons!,J)
    hb = AD.SparseReverseADHessian(n,f,m,cons!,H)
    nlp = AD.ADNLPModel!(f,x0,lower,upper,cons!,docp.bounds.con_l,docp.bounds.con_u;
        minimize=true,gradient_backend=AD.ReverseDiffADGradient,jacobian_backend=jb,hessian_backend=hb,
        hprod_backend=AD.EmptyADbackend,jtprod_backend=AD.EmptyADbackend,
        jprod_backend=AD.EmptyADbackend,ghjvprod_backend=AD.EmptyADbackend,show_time=false)
    return nlp,reduction
end

# Reconstruye una solución de OptimalControl a partir de los estados completos y del informe real del NLP reducido.
function reconstruir_solucion(docp,stats,reduction,cfg)
    full = stats.solution[reduction.map]
    T = CD.get_time_grid(full,docp)
    X = reduce(vcat,[permutedims(collect(CD.get_OCP_state_at_time_step(full,docp,i))) for i in eachindex(T)])
    U = stats.solution[reduction.annual]
    p,pc,bc = CD.parse_DOCP_solution_dual(docp,stats.multipliers;
        nlp_model_backend=CD.ADNLPBackend(),nlp_solution=stats)
    objective,iterations,violation,message,status,successful = CD.SolverInfos(stats,docp.nlp)
    policy = t -> control_anual(t,U,cfg) # Reconstrucción constante por año, sin interpolación lineal.
    sol = CM.build_solution(docp.ocp,T,X,policy,Float64[],p;
        objective=objective,iterations=iterations,constraints_violation=violation,
        message=message,status=status,successful=successful,
        path_constraints_dual=pc,boundary_constraints_dual=bc)
    return sol,U,full,T,X
end


# Lee los controles y estados guardados conservando todos sus dígitos.
function leer_numeros(path)
    rows = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end] if !isempty(line)]
    return reduce(vcat, permutedims.(rows))
end

# Construye la misma malla y semilla de la ejecución original, sin llamar a Ipopt.
function preparar_discretizacion(ocp, data, cfg, seleccion)
    n = length(años_control(cfg))
    k = seleccion.subintervalos_por_año
    t0, tf = cfg.año_inicio-2016., cfg.año_terminal-2016.
    grid = k == 1 ? collect(t0:tf) : collect(range(t0, tf; length=n*k+1))
    U0 = seleccion.inicializacion === nothing ?
        [cfg.fraccion_inicial*limite_control(t,data,cfg) for t in grid[1:end-1]] :
        leer_numeros(seleccion.inicializacion)[:,2]
    length(U0) == n || error("Se requiere una tasa inicial por año")
    init = construir_inicializacion(U0, data, cfg)
    docp = CD.direct_transcription(ocp, :adnlp, :ipopt; time_grid=grid,
        disc_method=cfg.esquema, init=init, adnlp_backend=cfg.backend_ad)
    nlp, reduction = k == 1 ? (docp.nlp, nothing) : reducir_nlp(docp, k)
    return (docp=docp, nlp=nlp, reduction=reduction, grid=grid, init=init, U0=U0)
end

# Resuelve únicamente cuando el programa principal solicita optimizar de forma explícita.
function resolver_discretizado(ocp, data, cfg, seleccion)
    if seleccion.subintervalos_por_año == 1
        grid = collect((cfg.año_inicio-2016.):(cfg.año_terminal-2016.))
        U0 = [cfg.fraccion_inicial*limite_control(t,data,cfg) for t in grid[1:end-1]]
        init = construir_inicializacion(U0,data,cfg)
        sol = OptimalControl.solve(ocp,:adnlp,:ipopt;time_grid=grid,
            disc_method=cfg.esquema,init=init,adnlp_backend=cfg.backend_ad,
            tol=cfg.tolerancia_ipopt,max_iter=cfg.iteraciones_maximas,
            print_level=cfg.nivel_impresion,bound_relax_factor=0.)
        U = [escalar(OptimalControl.control(sol)(t)) for t in grid[1:end-1]]
        T = collect(OptimalControl.time_grid(sol))
        X = reduce(vcat,[permutedims(OptimalControl.state(sol)(t)) for t in T])
        return (solution=sol,U=U,T=T,X=X,stats=nothing,full=nothing,discretizacion=nothing)
    end
    disc = preparar_discretizacion(ocp,data,cfg,seleccion)
    stats = NLPModelsIpopt.ipopt(disc.nlp;tol=cfg.tolerancia_ipopt,
        max_iter=cfg.iteraciones_maximas,print_level=cfg.nivel_impresion,bound_relax_factor=0.)
    sol,U,full,T,X = reconstruir_solucion(disc.docp,stats,disc.reduction,cfg)
    return (solution=sol,U=U,T=T,X=X,stats=stats,full=full,discretizacion=disc)
end
