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

