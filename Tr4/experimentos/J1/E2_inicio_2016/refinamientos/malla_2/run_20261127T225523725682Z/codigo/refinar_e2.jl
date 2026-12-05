module RefinamientoE2
using TOML, SHA, Dates, SparseArrays, LinearAlgebra, ForwardDiff, Test
# Carga el campo científico congelado de E2; la ruta alternativa permite probar este archivo común.
const BASE = isfile(joinpath(@__DIR__,"lanzador_experimento.jl")) ? (@__DIR__) :
    joinpath(@__DIR__,"..","E2_inicio_2016","codigo")
include(joinpath(BASE,"lanzador_experimento.jl"))
const CD = C.OptimalControl.CTDirect
const CM = C.OptimalControl.CTModels
const NM = CD.NLPModels
const AD = Base.get_extension(CD,:CTDirectExtADNLP).ADNLPModels

# Lee tablas numéricas guardadas sin interpolar ni redondear sus controles.
function leer_numeros(path)
    rows = [parse.(Float64,split(line,',')) for line in readlines(path)[2:end] if !isempty(line)]
    return reduce(vcat,permutedims.(rows))
end

# Identifica los controles repetidos con una sola variable por año y deja libres todos los estados y etapas.
function mapa_anual(docp,k)
    n = docp.dim_NLP_variables
    year_at = zeros(Int,n)
    indices = collect(1:n)
    # Asocia cada posición de control del NLP completo con su año mediante índices enteros.
    for i in 1:docp.time.steps
        position = only(CD.get_OCP_control_at_time_step(indices,docp,i))
        year_at[position] = div(i-1,k)+1
    end
    map, representatives, annual = zeros(Int,n),Int[],zeros(Int,25)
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
    length(unique(annual)) == 25 || error("No se obtuvieron exactamente 25 controles independientes")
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

# Contrasta objetivo, restricciones y derivadas direccionales para detectar errores de identificación o dispersidad.
function probar_reduccion(nlp,docp,reduction)
    z = copy(nlp.meta.x0)
    map = reduction.map
    full = z[map]
    f = w -> CD.DOCP_objective(w[map],docp)
    cons = w -> begin
        out = similar(w,docp.dim_NLP_constraints)
        CD.DOCP_constraints!(out,w[map],docp)
        out
    end
    direction = .001 .* sin.(collect(1:length(z)))
    lambda = .01 .* cos.(collect(1:docp.dim_NLP_constraints))
    gradient_error = abs(dot(NM.grad(nlp,z),direction)-ForwardDiff.derivative(a->f(z+a*direction),0.))
    jac_error = maximum(abs.(NM.jac(nlp,z)*direction-
        vec(ForwardDiff.jacobian(a->cons(z+a[1]*direction),[0.]))))
    L = a -> f(z+a*direction)+dot(lambda,cons(z+a*direction))
    second = ForwardDiff.derivative(a->ForwardDiff.derivative(L,a),0.)
    hessian = Symmetric(NM.hess(nlp,z,lambda),:L)
    hess_error = abs(dot(direction,hessian*direction)-second)
    @testset "Reducción anual exacta y derivadas" begin
        @test length(unique(reduction.annual)) == 25
        @test NM.obj(nlp,z) == CD.DOCP_objective(full,docp)
        @test NM.cons(nlp,z) == cons(z)
        @test gradient_error < 1e-10
        @test jac_error < 1e-10
        @test hess_error < 1e-10
    end
    return Dict("gradient_directional_error"=>gradient_error,"jacobian_directional_error"=>jac_error,
        "hessian_directional_error"=>hess_error,"independent_controls"=>25,
        "full_variables"=>length(full),"reduced_variables"=>length(z),"tests_passed"=>6)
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
    policy = t -> C.control_anual(t,U,cfg) # Reconstrucción constante por año, sin interpolación lineal.
    sol = CM.build_solution(docp.ocp,T,X,policy,Float64[],p;
        objective=objective,iterations=iterations,constraints_violation=violation,
        message=message,status=status,successful=successful,
        path_constraints_dual=pc,boundary_constraints_dual=bc)
    return sol,U,full,T,X
end

# Aplica todos los criterios científicos originales y añade una comprobación de malla basada en redondeo de máquina.
function validar_refinamiento(sol,U,full,T,X,replay,data,cfg,docp,reduction,k)
    original = C.validar_solucion(sol,U,replay,data,cfg)
    requested = collect(range(0.,25.;length=25*k+1))
    tau = 8eps(Float64)*max(1.,abs(first(T)),abs(last(T))) # Cota de redondeo de normalizar y reconstruir tiempos.
    grid_error = maximum(abs.(T-requested))
    repeats = [only(CD.get_OCP_control_at_time_step(full,docp,i)) for i in 1:25*k]
    control_error = maximum(abs.(repeats-repeat(U;inner=k)))
    errors = zeros(length(T),8)
    pop_f_direct = maximum(abs.(sum(X[:,1:6];dims=2).-1))
    pop_m_direct = maximum(abs.(sum(X[:,7:8];dims=2).-1))
    # Compara en todos los nodos de integración, además de las fronteras anuales originales.
    for (i,t) in enumerate(T)
        index = Q.indice_anual(t,cfg)
        errors[i,:] .= abs.(X[i,1:8]-replay.segments[index](t)[1:8])
    end
    maximum_at = argmax(errors)
    stage_error = 0.
    disc = CD.disc_model(docp)
    # Contrasta todos los parámetros del proveedor en cada etapa interior de cada subintervalo.
    for i in 1:25*k, c in disc.butcher_c
        t = T[i]+c*(T[i+1]-T[i])
        year = 2016+div(i-1,k)
        a,b = Q.tasas_control(t,data),Q.tasas_control(t,data;annual_year=year)
        # Incluye transmisión, progresión, demografía, recuperación y protección vacunal.
        for name in keys(a)
            stage_error = max(stage_error,abs(getproperty(a,name)-getproperty(b,name)))
        end
    end
    continuity = maximum(maximum(abs.(replay.segments[i].u[end]-replay.segments[i+1].u[1])) for i in 1:24)
    validation = deepcopy(original)
    validation["original_checks"] = copy(original["checks"])
    checks = validation["checks"]
    checks["annual_control"] = length(U)==25 && grid_error<=tau && control_error==0. &&
        length(unique(reduction.annual))==25 && length(T)==25*k+1
    checks["states_match_reintegration"] = maximum(errors)<=cfg.tolerancia_estado
    checks["states_nonnegative"] &= minimum(X[:,1:8])>=-cfg.tolerancia_no_negatividad
    checks["populations_conserved"] &= max(pop_f_direct,pop_m_direct)<=cfg.tolerancia_poblacion
    checks["annual_provider_stages"] = stage_error==0.
    checks["annual_state_continuity"] = continuity==0.
    validation["accepted"] = all(values(checks))
    validation["historical_exact_annual_check"] = original["checks"]["annual_control"]
    validation["requested_mesh_exact_check"] = T==requested
    validation["temporal_roundoff_tolerance"] = tau
    validation["max_temporal_roundoff"] = grid_error
    validation["temporal_tolerance_explanation"] = "8*eps(Float64)*max(1,abs(t0),abs(tf)); solo reconocimiento de nodos, nunca tolerancia epidemiológica"
    validation["max_state_reintegration_error_annual"] = original["max_state_reintegration_error"]
    validation["max_state_reintegration_error"] = maximum(errors)
    validation["max_state_error_calendar_year"] = 2016+T[maximum_at[1]]
    validation["max_state_error_time"] = T[maximum_at[1]]
    validation["max_state_error_compartment"] = String(C.Tr4F0F1.COMPARTIMENTOS[maximum_at[2]])
    validation["max_direct_female_population_error"] = pop_f_direct
    validation["max_direct_male_population_error"] = pop_m_direct
    validation["minimum_direct_state_all_nodes"] = minimum(X[:,1:8])
    validation["shared_control_error"] = control_error
    validation["provider_stage_error"] = stage_error
    validation["continuity_error"] = continuity
    validation["subintervals_per_year"] = k
    validation["independent_annual_controls"] = 25
    return validation,original,errors
end

# Registra todos los archivos de código y configuración antes de ejecutar el optimizador.
function inventario(root)
    paths = String[]
    # Recorre solo fuentes y entradas, excluyendo las salidas que se crearán a continuación.
    for sub in ("codigo","configuracion")
        # Conserva rutas relativas para que el experimento pueda moverse completo.
        for (directory,_,files) in walkdir(joinpath(root,sub)), name in files
            push!(paths,relpath(joinpath(directory,name),root))
        end
    end
    sort!(paths)
    return Dict("paths"=>paths,"sha256"=>[huella(joinpath(root,p)) for p in paths])
end

# Ejecuta una única malla congelada y conserva tanto la prueba exacta histórica como la nueva validación justificada.
function ejecutar_refinamiento(root;optimizar=false)
    verificar_archivo(root)
    settings = TOML.parsefile(joinpath(root,"configuracion","refinamiento.toml"))
    k = settings["subintervals_per_year"]
    k in (1,2,4) || error("Solo se autorizaron las mallas 1, 2 y 4")
    profile = TOML.parsefile(joinpath(root,"configuracion","perfil.toml"))
    string(VERSION)==TOML.parsefile(joinpath(@__DIR__,"Manifest.toml"))["julia_version"] ||
        error("La versión de Julia difiere de la preservada")
    result = joinpath(root,"resultados")
    isfile(joinpath(result,"validacion.toml")) && error("Esta ejecución ya tiene resultados; cree una carpeta nueva")
    mkpath(result)
    entry = preparar_entrada(root,result)
    cfg = configuracion_perfil(profile,entry)
    data = C.cargar_datos(cfg)
    initial_controls = leer_numeros(joinpath(root,"configuracion","inicializacion","control_anual.csv"))[:,2]
    length(initial_controls)==25 || error("La inicialización debe contener 25 tasas")
    init = C.construir_inicializacion(initial_controls,data,cfg) # Reintegra las tasas anteriores; no reutiliza sus errores de colocación.
    grid = collect(range(0.,25.;length=25*k+1))
    ocp = C.construir_problema(data,cfg) # Misma formulación científica; la reducción impone el control anual.
    docp = CD.direct_transcription(ocp,:adnlp,:ipopt;time_grid=grid,disc_method=cfg.esquema,
        init=init,adnlp_backend=cfg.backend_ad)
    nlp,reduction = reducir_nlp(docp,k)
    tests = probar_reduccion(nlp,docp,reduction)
    sources = inventario(root)
    metadata = Dict("experiment_id"=>"E2_inicio_2016","run_id"=>basename(root),
        "execution_time_utc"=>Dates.format(Dates.now(Dates.UTC),"yyyy-mm-ddTHH:MM:SS.sss")*"Z",
        "profile"=>profile,"refinement"=>settings,"environment"=>versiones(),"frozen_sources"=>sources,
        "derivative_tests"=>tests,"independent_controls"=>25,"integration_intervals"=>25*k,
        "control_identification"=>"x_full=P*x_reduced; las posiciones de u del mismo año comparten exactamente una variable",
        "derivative_identity"=>"grad=P'*grad_full; J=J_full*P; H=P'*H_full*P",
        "initialization"=>"Tasas anuales de la ejecución anterior y estados obtenidos por reintegración independiente; sin multiplicadores previos",
        "scientific_formulation_unchanged"=>true,"acceptance_tolerances_unchanged"=>true,
        "global_optimality_claimed"=>false)
    escribir_toml(joinpath(result,"manifiesto_pre_ejecucion.toml"),metadata)
    if !optimizar
        escribir_toml(joinpath(result,"pruebas_reduccion.toml"),tests)
        println("Reducción y derivadas verificadas sin optimizar: ",root)
        return nothing
    end
    stats = open(joinpath(result,"ipopt.log"),"w") do io
        redirect_stdio(stdout=io,stderr=io) do
            println("Gauss–Legendre 3; ",k," subintervalos/año; exactamente 25 tasas independientes")
            C.NLPModelsIpopt.ipopt(nlp;tol=cfg.tolerancia_ipopt,max_iter=cfg.iteraciones_maximas,
                print_level=cfg.nivel_impresion,bound_relax_factor=0.)
        end
    end
    sol,U,full,T,X = reconstruir_solucion(docp,stats,reduction,cfg)
    replay = C.reintegrar(U,data,cfg)
    validation,original,errors = validar_refinamiento(sol,U,full,T,X,replay,data,cfg,docp,reduction,k)
    validation["optimizer_dual_feasibility"] = stats.dual_feas
    validation["max_control_change_from_previous"] = maximum(abs.(U-initial_controls))
    escribir_toml(joinpath(result,"validacion_criterio_original.toml"),original)
    C.exportar_resultados(sol,U,replay,validation,data,cfg,result)
    C.registrar_fuentes(result,data,cfg)
    C.guardar_csv(joinpath(result,"nodos_malla.csv"),["t","year",String.(C.Tr4F0F1.COMPARTIMENTOS)...,"z"],
        [(T[i],2016+T[i],X[i,:]...) for i in eachindex(T)])
    C.guardar_csv(joinpath(result,"errores_por_nodo.csv"),["t","year",String.(C.Tr4F0F1.COMPARTIMENTOS)...],
        [(T[i],2016+T[i],errors[i,:]...) for i in eachindex(T)])
    C.guardar_csv(joinpath(result,"diferencias_control.csv"),
        ["year","u_previous","u_current","difference","absolute_difference"],
        [(2015+i,initial_controls[i],U[i],U[i]-initial_controls[i],abs(U[i]-initial_controls[i])) for i in 1:25])
    C.guardar_csv(joinpath(result,"variables_nlp_reducido.csv"),["index","value","lower","upper"],
        [(i,stats.solution[i],nlp.meta.lvar[i],nlp.meta.uvar[i]) for i in eachindex(stats.solution)])
    C.guardar_csv(joinpath(result,"multiplicadores_restricciones.csv"),["index","multiplier"],
        [(i,stats.multipliers[i]) for i in eachindex(stats.multipliers)])
    C.guardar_csv(joinpath(result,"mapa_variables.csv"),["full_index","reduced_index","control_year"],
        [(i,reduction.map[i],reduction.year_at[i]==0 ? 0 : 2015+reduction.year_at[i]) for i in eachindex(full)])
    figures = figuras_experimento(U,replay,validation,data,cfg,joinpath(root,"figuras"))
    metadata["accepted"] = validation["accepted"]
    metadata["validation"] = validation
    metadata["results_path"] = result
    metadata["figures_path"] = figures
    metadata["frozen_sources_unchanged"] = inventario(root)==sources
    metadata["protected_archive_unchanged"] = verificar_archivo(root)
    metadata["result_paths"] = sort([relpath(joinpath(result,p),root) for p in readdir(result)])
    metadata["result_sha256"] = [huella(joinpath(root,p)) for p in metadata["result_paths"]]
    metadata["figure_paths"] = sort([relpath(joinpath(figures,p),root) for p in readdir(figures)])
    metadata["figure_sha256"] = [huella(joinpath(root,p)) for p in metadata["figure_paths"]]
    escribir_toml(joinpath(root,"manifiesto_ejecucion.toml"),metadata)
    println("Malla ",k,": ",stats.status,", ",stats.iter," iteraciones; aceptada=",validation["accepted"])
    println("Mayer=",validation["mayer_terminal_z"],"; cuadratura=",validation["independent_cost_integral"])
    println("Error máximo=",validation["max_state_reintegration_error"]," en ",
        validation["max_state_error_compartment"],", año ",validation["max_state_error_calendar_year"])
    println("Carpeta: ",root)
    return (root=root,validation=validation)
end

end # module

# Ejecuta exclusivamente la carpeta explícita; la opción de optimización debe indicarse.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)>=1 || error("Indicar la carpeta congelada de la malla")
    RefinamientoE2.ejecutar_refinamiento(abspath(ARGS[1]);
        optimizar=length(ARGS)>=2 && ARGS[2]=="--ejecutar")
end


