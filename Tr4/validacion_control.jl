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

# Integra por Simpson contribuciones evaluadas sobre una trayectoria independiente del método directo.
function cuadratura_independiente(U,replay,data,cfg)
    parts = zeros(6)
    # Recorre años para evitar que la cuadratura mezcle tasas o límites de dos intervalos.
    for (i,year) in enumerate(años_control(cfg))
        sol = replay.segments[i]
        n = cfg.muestras_por_año
        h = 1/n
        # Aplica pesos de Simpson a cada muestra, fijando el proveedor del año completo.
        for k in 0:n
            t = year-2016+k*h
            weight = k == 0 || k == n ? 1 : isodd(k) ? 4 : 2
            parts .+= (h/3)*weight .* componentes_costo(t,sol(t)[1:8],U[i],data,cfg;annual_year=year)
        end
    end
    return parts
end

# Audita convergencia, restricciones e independencia del costo antes de aceptar la solución.
function validar_solucion(sol,U,replay,data,cfg)
    t0,tf = cfg.año_inicio-2016.,cfg.año_terminal-2016.
    x0 = estado_inicio(data,cfg)
    direct_initial = OptimalControl.state(sol)(t0)
    terminal = OptimalControl.state(sol)(tf)
    parts = cuadratura_independiente(U,replay,data,cfg)
    integral = sum(parts)
    cost_error = abs(terminal[9]-integral)
    cost_tolerance = cfg.tolerancia_costo_absoluta+
                     cfg.tolerancia_costo_relativa*max(1.,abs(integral))
    max_state_error = maximum(abs.(replay.boundary[:,1:8]-
        reduce(vcat,[permutedims(OptimalControl.state(sol)(t)[1:8]) for t in t0:tf]))) # Solo nodos de colocación.
    pop_f = maximum(abs.(sum(replay.x[:,1:6];dims=2).-1))
    pop_m = maximum(abs.(sum(replay.x[:,7:8];dims=2).-1))
    direct_states = reduce(vcat,[permutedims(OptimalControl.state(sol)(t)[1:8]) for t in t0:tf]) # Nodos restringidos.
    control_violation = 0.
    roundtrip_error = 0.
    coverage_violation = 0.
    # Comprueba límites equivalentes y la conversión inversa para cada tasa anual independiente.
    for (i,year) in enumerate(años_control(cfg))
        w = data.demographic[year-2016+1]["w_f"]
        upper = cobertura_a_tasa(cfg.c_max,w,cfg.T_v)
        coverage = tasa_a_cobertura(U[i],w,cfg.T_v)
        roundtrip_error = max(roundtrip_error,abs(cobertura_a_tasa(coverage,w,cfg.T_v)-U[i]))
        control_violation = max(control_violation,-U[i],U[i]-upper)
        coverage_violation = max(coverage_violation,-coverage,coverage-cfg.c_max)
    end
    baseline = reintegrar(zeros(length(U)),data,cfg)
    baseline_cost = sum(cuadratura_independiente(zeros(length(U)),baseline,data,cfg))
    component_names = ("HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion")
    checks = Dict(
        "optimizer_converged"=>OptimalControl.successful(sol),
        "optimizer_feasible"=>OptimalControl.constraints_violation(sol)<=1e-8,
        "initial_state_continuous"=>maximum(abs.(direct_initial[1:8]-x0))<=cfg.tolerancia_no_negatividad &&
                                    replay.x[1,1:8] == x0,
        "accumulator_initial_zero"=>abs(direct_initial[9])<=cfg.tolerancia_no_negatividad && replay.x[1,9]==0.,
        "states_nonnegative"=>min(minimum(replay.x[:,1:8]),minimum(direct_states))>=-cfg.tolerancia_no_negatividad,
        "coverage_rate_roundtrip"=>roundtrip_error<=1e-13,
        "populations_conserved"=>max(pop_f,pop_m)<=cfg.tolerancia_poblacion,
        "control_bounds"=>control_violation<=cfg.tolerancia_no_negatividad,
        "coverage_bounds"=>coverage_violation<=cfg.tolerancia_no_negatividad,
        "annual_control"=>length(U)==length(años_control(cfg)) &&
                          OptimalControl.time_grid(sol)==collect(t0:tf),
        "mayer_matches_independent_integral"=>cost_error<=cost_tolerance,
        "reintegrated_z_matches_quadrature"=>abs(replay.x[end,9]-integral)<=cost_tolerance,
        "states_match_reintegration"=>max_state_error<=cfg.tolerancia_estado,
        "historical_sources_unchanged"=>verificar_fuentes(data),
        "no_worse_than_zero_vaccination"=>integral<=baseline_cost+cost_tolerance)
    return Dict("accepted"=>all(values(checks)),"checks"=>checks,
        "optimizer_status"=>string(OptimalControl.status(sol)),
        "optimizer_message"=>string(OptimalControl.message(sol)),
        "optimizer_iterations"=>OptimalControl.iterations(sol),
        "optimizer_constraint_violation"=>OptimalControl.constraints_violation(sol),
        "mayer_terminal_z"=>terminal[9],"independent_cost_integral"=>integral,
        "reintegrated_terminal_z"=>replay.x[end,9],"mayer_integral_abs_error"=>cost_error,
        "mayer_integral_tolerance"=>cost_tolerance,"max_state_reintegration_error"=>max_state_error,
        "state_reintegration_tolerance"=>cfg.tolerancia_estado,
        "minimum_epidemiological_state"=>minimum(replay.x[:,1:8]),
        "max_female_population_error"=>pop_f,"max_male_population_error"=>pop_m,
        "max_conversion_roundtrip_error"=>roundtrip_error,
        "minimum_direct_state"=>minimum(direct_states),
        "max_control_violation"=>control_violation,"max_coverage_violation"=>coverage_violation,
        "zero_vaccination_cost"=>baseline_cost,"cost_components"=>Dict(zip(component_names,parts)),
        "control_values_count"=>length(U),"z_initial"=>replay.x[1,9],
        "weights_interpretation"=>"Contribuciones calculadas; no se presupone la jerarquía deseada.")
end

# Aplica todos los criterios científicos originales y añade una comprobación de malla basada en redondeo de máquina.
function validar_refinamiento(sol,U,full,T,X,replay,data,cfg,docp,reduction,k)
    original = validar_solucion(sol,U,replay,data,cfg)
    n = length(años_control(cfg))
    t0, tf = cfg.año_inicio-2016., cfg.año_terminal-2016.
    requested = collect(range(t0,tf;length=n*k+1))
    tau = 8eps(Float64)*max(1.,abs(first(T)),abs(last(T))) # Cota de redondeo de normalizar y reconstruir tiempos.
    grid_error = maximum(abs.(T-requested))
    repeats = [only(CD.get_OCP_control_at_time_step(full,docp,i)) for i in 1:n*k]
    control_error = maximum(abs.(repeats-repeat(U;inner=k)))
    errors = zeros(length(T),8)
    pop_f_direct = maximum(abs.(sum(X[:,1:6];dims=2).-1))
    pop_m_direct = maximum(abs.(sum(X[:,7:8];dims=2).-1))
    # Compara en todos los nodos de integración, además de las fronteras anuales originales.
    for (i,t) in enumerate(T)
        index = indice_anual(t,cfg)
        errors[i,:] .= abs.(X[i,1:8]-replay.segments[index](t)[1:8])
    end
    maximum_at = argmax(errors)
    stage_error = 0.
    disc = CD.disc_model(docp)
    # Contrasta todos los parámetros del proveedor en cada etapa interior de cada subintervalo.
    for i in 1:n*k, c in disc.butcher_c
        t = T[i]+c*(T[i+1]-T[i])
        year = cfg.año_inicio+div(i-1,k)
        a,b = tasas_control(t,data),tasas_control(t,data;annual_year=year)
        # Incluye transmisión, progresión, demografía, recuperación y protección vacunal.
        for name in keys(a)
            stage_error = max(stage_error,abs(getproperty(a,name)-getproperty(b,name)))
        end
    end
    continuity = maximum(maximum(abs.(replay.segments[i].u[end]-replay.segments[i+1].u[1])) for i in 1:(n-1))
    validation = deepcopy(original)
    validation["original_checks"] = copy(original["checks"])
    checks = validation["checks"]
    checks["annual_control"] = length(U)==n && grid_error<=tau && control_error==0. &&
        length(unique(reduction.annual))==n && length(T)==n*k+1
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
    validation["max_state_error_compartment"] = String(COMPARTIMENTOS[maximum_at[2]])
    validation["max_direct_female_population_error"] = pop_f_direct
    validation["max_direct_male_population_error"] = pop_m_direct
    validation["minimum_direct_state_all_nodes"] = minimum(X[:,1:8])
    validation["shared_control_error"] = control_error
    validation["provider_stage_error"] = stage_error
    validation["continuity_error"] = continuity
    validation["subintervals_per_year"] = k
    validation["independent_annual_controls"] = n
    return validation,original,errors
end


# Aplica los criterios originales anuales o los criterios preservados de la malla refinada.
function validar_ejecucion(resultado, replay, data, cfg, seleccion)
    if seleccion.subintervalos_por_año == 1
        return validar_solucion(resultado.solution, resultado.U, replay, data, cfg)
    end
    disc = resultado.discretizacion
    validation, _, _ = validar_refinamiento(resultado.solution, resultado.U, resultado.full,
        resultado.T, resultado.X, replay, data, cfg, disc.docp, disc.reduction,
        seleccion.subintervalos_por_año)
    return validation
end

# Reintegra una política aceptada y contrasta sus tablas sin ejecutar ningún optimizador.
function validar_referencia(contexto)
    seleccion, data, cfg = contexto.seleccion, contexto.datos, contexto.cfg
    referencia = seleccion.referencia
    guardada = TOML.parsefile(joinpath(referencia,"validacion.toml"))
    tasas = leer_numeros(joinpath(referencia,"control_anual.csv"))
    U = tasas[:,2]
    replay = reintegrar(U,data,cfg)
    anterior = leer_numeros(joinpath(referencia,"trayectoria_controlada.csv"))
    archivo_nodos = seleccion.subintervalos_por_año == 1 ? "nodos_metodo_directo.csv" : "nodos_malla.csv"
    nodos = leer_numeros(joinpath(referencia,archivo_nodos))
    T, X = nodos[:,1], nodos[:,3:11]
    parts = cuadratura_independiente(U,replay,data,cfg)
    names = ("HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion")
    integral = sum(parts)
    tolerancia_costo = cfg.tolerancia_costo_absoluta + cfg.tolerancia_costo_relativa*max(1.,abs(integral))
    error_trayectoria = maximum(abs.(replay.x-anterior[:,3:11]))
    error_nodos = maximum(maximum(abs.(X[i,1:8]-replay.segments[indice_anual(t,cfg)](t)[1:8]))
        for (i,t) in enumerate(T))
    error_componentes = maximum(abs(parts[i]-guardada["cost_components"][name]) for (i,name) in enumerate(names))
    violacion_control = maximum(max(0.,-u,u-limite_control(cfg.año_inicio - 2016.0 + i - 1,data,cfg))
        for (i,u) in enumerate(U))
    error_poblacion = max(maximum(abs.(sum(replay.x[:,1:6];dims=2).-1)),
        maximum(abs.(sum(replay.x[:,7:8];dims=2).-1)),
        maximum(abs.(sum(X[:,1:6];dims=2).-1)),maximum(abs.(sum(X[:,7:8];dims=2).-1)))
    n, k = length(años_control(cfg)), seleccion.subintervalos_por_año
    esperada = collect(range(cfg.año_inicio-2016.,cfg.año_terminal-2016.;length=n*k+1))
    tau = k == 1 ? 0. : 8eps(Float64)*max(1.,abs(first(T)),abs(last(T)))
    checks = Dict(
        "accepted_reference"=>guardada["accepted"] && all(values(guardada["checks"])),
        "initial_state"=>replay.x[1,1:8]==estado_inicio(data,cfg) &&
            maximum(abs.(X[1,1:8]-estado_inicio(data,cfg)))<=cfg.tolerancia_no_negatividad,
        "accumulator_initial_zero"=>replay.x[1,9]==0. && abs(X[1,9])<=cfg.tolerancia_no_negatividad,
        "annual_controls"=>length(U)==n && tasas[:,1]==collect(años_control(cfg)),
        "requested_mesh"=>length(T)==n*k+1 && maximum(abs.(T-esperada))<=tau,
        "trajectory_times"=>replay.t==anterior[:,1],
        "saved_trajectory"=>error_trayectoria<=cfg.tolerancia_estado,
        "direct_nodes"=>error_nodos<=cfg.tolerancia_estado,
        "control_bounds"=>violacion_control<=cfg.tolerancia_no_negatividad,
        "states_nonnegative"=>min(minimum(X[:,1:8]),minimum(replay.x[:,1:8]))>=-cfg.tolerancia_no_negatividad,
        "populations_conserved"=>error_poblacion<=cfg.tolerancia_poblacion,
        "saved_cost"=>abs(integral-guardada["independent_cost_integral"])<=tolerancia_costo,
        "saved_components"=>error_componentes<=tolerancia_costo,
        "mayer_matches_integral"=>abs(X[end,9]-integral)<=tolerancia_costo,
        "reintegrated_mayer"=>abs(replay.x[end,9]-integral)<=tolerancia_costo,
        "protected_sources"=>verificar_fuentes(data) && verificar_experimento(seleccion))
    validation = Dict("accepted"=>all(values(checks)),"checks"=>checks,"optimizer_used"=>false,
        "reference_results"=>referencia,"independent_annual_controls"=>n,"subintervals_per_year"=>k,
        "independent_cost_integral"=>integral,"mayer_terminal_z"=>X[end,9],
        "max_saved_trajectory_error"=>error_trayectoria,"max_state_reintegration_error"=>error_nodos,
        "max_cost_component_error"=>error_componentes,"max_population_error"=>error_poblacion,
        "max_control_violation"=>violacion_control,"cost_tolerance"=>tolerancia_costo,
        "state_tolerance"=>cfg.tolerancia_estado,"temporal_roundoff_tolerance"=>tau,
        "cost_components"=>Dict(zip(names,parts)),"saved_optimizer_status"=>guardada["optimizer_status"])
    escribir_toml(joinpath(contexto.folder,"validacion_referencia.toml"),validation)
    guardar_csv(joinpath(contexto.folder,"trayectoria_reintegrada.csv"),
        ["t","year",String.(COMPARTIMENTOS)...,"z"],
        [(t,2016+t,replay.x[i,:]...) for (i,t) in enumerate(replay.t)])
    validation["accepted"] || error("La regresión de la referencia falló: " * contexto.folder)
    return (U=U,replay=replay,validation=validation,folder=contexto.folder)
end
