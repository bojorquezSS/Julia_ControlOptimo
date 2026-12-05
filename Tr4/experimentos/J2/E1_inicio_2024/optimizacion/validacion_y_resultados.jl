# Valida el resultado local mediante la integración y los contadores inmutables de la etapa 2.
function validar_solucion(result, repeated, docp, data, data_j1, baseline, derivatives)
    replay = FIJOS.simular(result.U, data)
    repeat_replay = FIJOS.simular(result.U, data)
    independent = FIJOS.simular_independiente(result.U, data_j1)
    fixed_checks = FIJOS.validar_politica(replay, repeat_replay, independent, data, data_j1)
    node_error = 0.0
    node_cost_error = 0.0
    # Contrasta todos los nodos de colocación con la integración independiente de la política.
    for i in eachindex(result.T)
        segment = min(i, 17)
        exact = replay.segmentos[segment](result.T[i])
        node_error = max(node_error, maximum(abs.(result.X[i, 1:8] - exact[1:8])))
        node_cost_error = max(node_cost_error, abs(result.X[i, 9] - exact[16]))
    end
    constraints = NM.cons(docp.nlp, result.full)
    constraint_violation = max(maximum(max.(docp.nlp.meta.lcon - constraints, 0.0)),
                               maximum(max.(constraints - docp.nlp.meta.ucon, 0.0)))
    bound_violation = max(maximum(max.(docp.nlp.meta.lvar - result.full, 0.0)),
                         maximum(max.(result.full - docp.nlp.meta.uvar, 0.0)))
    continuous_gradient = gradiente_continuo(result.U, data)
    projected_gradient = maximum(abs.(result.U - clamp.(result.U - continuous_gradient, -1.0, 1.0)))
    objective = result.stats.objective
    independent_cost = fixed_checks.totals[8]
    stage_f = maximum(abs.(sum(result.stages[:, 2:7]; dims=2) .- 1))
    stage_m = maximum(abs.(sum(result.stages[:, 8:9]; dims=2) .- 1))
    seed_control_indices = [only(CD.get_OCP_control_at_time_step(collect(1:length(result.full)), docp, i)) for i in 1:17]
    # Los criterios del NLP complementan las verificaciones de integración de la etapa anterior.
    checks = Dict(
        "ipopt_converged" => result.stats.status == :first_order,
        "repeated_ipopt_converged" => repeated.stats.status == :first_order,
        "NLP_feasible" => max(constraint_violation, bound_violation) <= 1e-8,
        "control_bounds" => all(u -> -1 <= u <= 1, result.U),
        "NLP_control_bound_definition" => all(docp.nlp.meta.lvar[seed_control_indices] .== -1) && all(docp.nlp.meta.uvar[seed_control_indices] .== 1),
        "seventeen_annual_controls" => length(unique(seed_control_indices)) == 17 && result.T == collect(8.0:25.0),
        "nodes_nonnegative" => minimum(result.X[:, 1:8]) >= -1e-10,
        "stages_nonnegative" => minimum(result.stages[:, 2:9]) >= -1e-10,
        "stages_populations" => max(stage_f, stage_m) <= 1e-9,
        "node_reintegration" => node_error <= TOL_ESTADO,
        "terminal_cost_quadrature" => abs(objective - independent_cost) <= TOL_COSTO,
        "terminal_cost_state" => abs(objective - result.X[end, 9]) <= 1e-10,
        "cost_state_reintegration" => node_cost_error <= TOL_COSTO,
        "no_worse_than_known_feasible_reference" => independent_cost <= UMBRAL_REFERENCIA + TOL_COSTO && independent_cost <= baseline.final[16] + TOL_COSTO,
        "optimizer_reproducibility" => maximum(abs.(result.U - repeated.U)) <= 1e-7 && abs(objective - repeated.stats.objective) <= 1e-8,
        "continuous_projected_gradient" => projected_gradient <= 5e-6,
        "automatic_derivatives" => derivatives["accepted"],
        "independent_policy_validation" => fixed_checks.accepted)
    metrics = Dict("optimizer_status" => string(result.stats.status),
        "optimizer_iterations" => result.stats.iter, "optimizer_primal_feasibility" => result.stats.primal_feas,
        "optimizer_dual_feasibility" => result.stats.dual_feas,
        "constraint_violation" => constraint_violation, "variable_bound_violation" => bound_violation,
        "collocation_objective" => objective, "reintegrated_cost" => replay.final[16],
        "independent_cost" => independent_cost, "reference_cost" => baseline.final[16],
        "terminal_quadrature_error" => abs(objective - independent_cost),
        "node_state_error" => node_error, "node_cost_error" => node_cost_error,
        "minimum_collocation_state" => minimum(result.X[:, 1:8]),
        "minimum_stage_state" => minimum(result.stages[:, 2:9]),
        "stage_population_f_error" => stage_f, "stage_population_m_error" => stage_m,
        "optimizer_repeat_control_error" => maximum(abs.(result.U - repeated.U)),
        "optimizer_repeat_objective_error" => abs(objective - repeated.stats.objective),
        "projected_continuous_gradient" => projected_gradient,
        "cost_acceptance_tolerance" => TOL_COSTO, "node_acceptance_tolerance" => TOL_ESTADO)
    return (accepted=all(values(checks)), checks=checks, metrics=metrics,
        replay=replay, independent=independent, fixed=fixed_checks, gradient=continuous_gradient)
end

# Recupera las políticas fijas y verifica que sus costos coincidan con la etapa 2 preservada.
function preparar_comparaciones(optimal, seed, data)
    saved = TOML.parsefile(joinpath(ETAPA2, "validacion.toml"))
    policies = []
    # Reutiliza la referencia ya integrada y simula de nuevo únicamente las otras dos políticas.
    for (name, value, label) in (("u_menos1", -1.0, "No new vaccination"),
        ("u_cero", 0.0, "Reference"), ("u_mas1", 1.0, "Double reference rate"))
        replay = value == 0 ? seed : FIJOS.simular(fill(value, 17), data)
        abs(replay.final[16] - saved["policies"][name]["J2"]) <= 1e-10 || error("Cambió la política fija $name")
        push!(policies, (name=name, label=label, replay=replay))
    end
    push!(policies, (name="optimizada", label="Optimized", replay=optimal))
    return policies
end

# Guarda las tasas y las coberturas equivalentes sin confundirlas con vacunaciones realizadas.
function guardar_tablas(folder, result, validation, policies, data)
    writecsv = FIJOS.escribir_csv
    annual = []
    baseline = only(filter(p -> p.name == "u_cero", policies)).replay
    # Incluye vacunaciones anuales y acumuladas, junto con los indicadores de control.
    for (i, year) in enumerate(FIJOS.ANIOS)
        ref = FIJOS.referencia_anual(year, data)
        u = result.U[i]
        k = FIJOS.tasa_aplicada(year, u, data)
        sol = validation.replay.segmentos[i]
        delta = sol.u[end] - sol.u[1]
        push!(annual, vcat([year, ref.c_nominal, ref.w, ref.c_ponderada, ref.k_ref, u, k,
            -expm1(-k) / ref.w, -expm1(-k), delta[14], sol.u[end][14]], delta[9:13], delta[15:16]))
    end
    writecsv(joinpath(folder, "control_anual.csv"), ["year", "c_ref_nominal", "w", "c_ref_weighted", "k_ref_per_year",
        "u_f", "k_f_per_year", "c_nominal_equivalent", "c_weighted_equivalent", "vaccinations_annual", "vaccinations_cumulative",
        "HPV_f_events", "HPV_m_events", "LSIL_events", "HSIL_events", "CC_events", "control_penalty", "J2_annual"], annual)
    comparisons, contributions, reductions, annual_policies = [], [], [], []
    # Exporta las cuatro políticas sobre la misma población normalizada y el mismo horizonte.
    for p in policies
        q = p.replay.final[9:13]
        weighted = collect(FIJOS.PESOS) .* q
        epi = sum(weighted)
        push!(comparisons, vcat([p.name, p.replay.final[16], epi, p.replay.final[15], p.replay.final[14]], q))
        push!(contributions, vcat([p.name], weighted, p.replay.final[15], p.replay.final[16]))
        delta = baseline.final[9:14] - p.replay.final[9:14]
        percent = 100 .* delta ./ baseline.final[9:14]
        push!(reductions, vcat([p.name], delta, percent))
        rows = []
        # Conserva ambos lados de cada frontera para inspeccionar continuidad y saltos de tasa.
        for (i, year) in enumerate(FIJOS.ANIOS)
            sol = p.replay.segmentos[i]
            change = sol.u[end] - sol.u[1]
            push!(annual_policies, vcat([p.name, year, change[14], sol.u[end][14]], change[9:13], change[15:16]))
            # La salida densa se guarda con doscientas subdivisiones por año.
            for j in 0:200
                t = Float64(year - 2016) + j / 200
                z = sol(t)
                f = FIJOS.flujos_j2(t, z[1:8], p.replay.U[i], year, data)
                push!(rows, vcat([t, 2016 + t, year, p.replay.U[i], FIJOS.tasa_aplicada(year, p.replay.U[i], data)],
                    z, f.epidemiologicos, f.vacunacion))
            end
        end
        policy_dir = joinpath(folder, p.name)
        mkdir(policy_dir)
        writecsv(joinpath(policy_dir, "trayectoria.csv"), vcat(["t", "calendar", "provider_year", "u_f", "k_f_per_year"],
            collect(string.(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["Q_HPV_f", "Q_HPV_m", "Q_LSIL", "Q_HSIL", "Q_CC", "Q_vac", "penalty", "J2"],
            ["q_If", "q_Im", "q_L", "q_H", "q_C", "q_vac"]), rows)
    end
    writecsv(joinpath(folder, "comparacion_politicas.csv"), ["policy", "J2", "epidemiological_cost", "control_penalty", "vaccinations", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC"], comparisons)
    writecsv(joinpath(folder, "contribuciones_costo.csv"), ["policy", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J2"], contributions)
    event_names = ["HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "vaccinations"]
    writecsv(joinpath(folder, "reducciones_vs_referencia.csv"), vcat(["policy"], "reduction_" .* event_names, "reduction_percent_" .* event_names), reductions)
    writecsv(joinpath(folder, "vacunaciones_y_eventos_anuales.csv"), ["policy", "year", "vaccinations_annual", "vaccinations_cumulative", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J2_annual"], annual_policies)
    writecsv(joinpath(folder, "nodos_colocacion.csv"), vcat(["t"], collect(string.(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z"]), [vcat(result.T[i], result.X[i, :]) for i in eachindex(result.T)])
    writecsv(joinpath(folder, "etapas_colocacion.csv"), vcat(["t"], collect(string.(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z"]), eachrow(result.stages))
    writecsv(joinpath(folder, "variables_NLP.csv"), ["index", "value"], [[i, value] for (i, value) in enumerate(result.full)])
    writecsv(joinpath(folder, "gradiente_costo_reintegrado.csv"), ["year", "derivative"], [[year, validation.gradient[i]] for (i, year) in enumerate(FIJOS.ANIOS)])
end

# Ejecuta optimización, repetición, aceptación y exportación en una carpeta nueva.
function ejecutar()
    BLAS.set_num_threads(1)
    preservation_before = verificar_preservacion()
    preservation_before["accepted"] || error("Preservación inicial fallida: $preservation_before")
    data = FIJOS.cargar_f1()
    data_j1 = FIJOS.cargar_j1_preservado()
    setup = preparar_nlp(data)
    derivatives = comprobar_derivadas(setup.docp)
    derivatives["accepted"] || error("Derivadas dispersas inconsistentes")
    root = joinpath(@__DIR__, "resultados")
    mkpath(root)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(root, "run_" * stamp)
    ispath(folder) && error("No se sobrescriben ejecuciones")
    mkdir(folder)
    seed = copy(setup.docp.nlp.meta.x0)
    println("Resolviendo J2-E1 desde u_f=0; Gauss–Legendre 3, 17 controles anuales")
    result = resolver(setup.docp, seed, joinpath(folder, "ipopt.log"))
    println("Estado Ipopt: ", result.stats.status, "; J2 de colocación: ", result.stats.objective)
    println("Repitiendo desde la misma semilla para verificar reproducibilidad")
    repeated = resolver(setup.docp, seed, joinpath(folder, "ipopt_repeticion.log"); print_level=0)
    validation = validar_solucion(result, repeated, setup.docp, data, data_j1, setup.seed, derivatives)
    providers = FIJOS.comprobar_proveedores(data, data_j1)
    report = Dict{String,Any}("accepted" => validation.accepted && providers["accepted"],
        "checks" => validation.checks, "metrics" => validation.metrics, "derivatives" => derivatives,
        "independent_policy_checks" => validation.fixed.checks, "independent_policy_metrics" => validation.fixed.metrics,
        "providers" => providers, "global_optimality_claimed" => false,
        "discretization" => "Gauss-Legendre 3; one constant control per annual interval",
        "initial_controls" => zeros(17), "optimal_controls" => result.U,
        "initial_state" => data.raw["state_2024"], "terminal_state_free" => true,
        "reference_threshold" => UMBRAL_REFERENCIA, "B2" => 6.0,
        "julia_version" => string(VERSION), "OptimalControl_version" => string(Base.pkgversion(OptimalControl)),
        "NLPModelsIpopt_version" => string(Base.pkgversion(NLPModelsIpopt)))
    FIJOS.escribir_toml(joinpath(folder, "validacion.toml"), report)
    report["accepted"] || error("Solución rechazada; revisar $folder/validacion.toml")
    policies = preparar_comparaciones(validation.replay, setup.seed, data)
    guardar_tablas(folder, result, validation, policies, data)
    figures = generar_figuras(policies, result.U, data, stamp)
    preservation_after = verificar_preservacion()
    report["preservation"] = preservation_after
    report["accepted"] &= preservation_after["accepted"]
    report["figure_paths"] = figures
    FIJOS.escribir_toml(joinpath(folder, "validacion.toml"), report)
    # Registra las fuentes nuevas y sus huellas junto a los artefactos definitivos.
    source_paths = [joinpath(@__DIR__, name) for name in ("optimizacion_j2.jl", "validacion_y_resultados.jl", "figuras_j2.jl", "ejecutar_optimizacion.jl", "preservacion_etapa3.toml")]
    FIJOS.escribir_toml(joinpath(folder, "fuentes_etapa3.toml"), Dict("paths" => source_paths,
        "sha256" => [bytes2hex(sha256(read(path))) for path in source_paths]))
    created = copy(source_paths)
    # Enumera todas las salidas nuevas de esta ejecución y las figuras definitivas.
    for (directory, _, files) in walkdir(folder)
        # El inventario conserva rutas absolutas que se pueden abrir en VS Code.
        for name in files
            push!(created, joinpath(directory, name))
        end
    end
    append!(created, figures)
    FIJOS.escribir_csv(joinpath(folder, "archivos_creados.csv"), ["absolute_path"], [[path] for path in sort!(created)])
    println("Aceptada: ", report["accepted"], "; J2 reintegrado: ", validation.replay.final[16])
    println("Resultados: ", folder)
    return (folder=folder, report=report, result=result, validation=validation, policies=policies)
end
