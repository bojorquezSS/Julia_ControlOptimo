# Guarda datos nodales y derivadas de cada intento, aunque una malla no pase los criterios numéricos.
function guardar_candidato(folder, result, setup, validation, derivatives, U0)
    report = Dict("accepted" => validation.accepted, "checks" => validation.checks,
        "metrics" => validation.metrics, "independent_metrics" => validation.policy.metrics,
        "initial_controls" => U0, "derivatives" => derivatives, "global_optimality_claimed" => false)
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    escribir_csv(joinpath(folder, "control_anual.csv"), ["year", "u_f"], [[year, result.U[i]] for (i, year) in enumerate(ANIOS)])
    escribir_csv(joinpath(folder, "nodos_colocacion.csv"), vcat(["t"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z", "Q_vac"]),
        [vcat(result.T[i], result.X[i, :]) for i in eachindex(result.T)])
    return nothing
end

# Ejecuta un candidato con registro nativo, derivadas contrastadas e inicialización GL3 factible.
function ejecutar_candidato(folder, U0, k, data, archived)
    mkdir(folder)
    setup = preparar_nlp(data, U0; k=k)
    derivatives = comprobar_derivadas(setup)
    derivatives["accepted"] || error("Fallaron las derivadas de J3")
    initial_errors = errores_factibilidad(setup, setup.nlp.meta.x0)
    max(initial_errors.constraints, initial_errors.bounds) <= 1e-8 || error("La semilla GL3 no es factible")
    escribir_toml(joinpath(folder, "entrada.toml"), Dict("subintervals_per_year" => k,
        "independent_controls" => 17, "initial_controls" => U0, "tol" => 1e-10,
        "max_iter" => 1000, "bound_relax_factor" => 0.0, "backend" => "manual",
        "capacity_tolerance_for_validation" => TOL_CAPACIDAD, "capacity_bounds_relaxed" => false,
        "seed_constraint_violation" => initial_errors.constraints, "seed_bound_violation" => initial_errors.bounds,
        "seed_capacity_violation" => initial_errors.capacity, "seed_newton_residual" => setup.newton_error))
    result = resolver(setup, copy(setup.nlp.meta.x0), joinpath(folder, "ipopt.log"))
    validation = validar_solucion(result, setup, data, archived)
    guardar_candidato(folder, result, setup, validation, derivatives, U0)
    println("Candidato J3: ", basename(folder), "; ", result.stats.status, "; J=", validation.replay.final[16],
        "; mínimo margen de capacidad=", minimum(validation.slacks), "; aceptado=", validation.accepted)
    result.stats.status == :first_order || error("Ipopt no convergió; revisar antes de continuar")
    return (result=result, setup=setup, validation=validation, derivatives=derivatives)
end

# Exporta el control, las capacidades y los multiplicadores conservando también sus unidades normalizadas.
function guardar_resultados(folder, chosen, policies, data)
    result, setup, validation = chosen.result, chosen.setup, chosen.validation
    annual, caps = [], []
    # Los incrementos se calculan con los dos extremos del mismo año y del mismo horizonte.
    for (i, year) in enumerate(ANIOS)
        ref = referencia_anual(year, data)
        sol = validation.replay.segmentos[i]
        delta = sol.u[end] - sol.u[1]
        q, capacity = delta[14], ref.w
        slack = capacity - q
        push!(annual, vcat([year, result.U[i], ref.k_ref, tasa_aplicada(year, result.U[i], data),
            q, sol.u[end][14], capacity, slack, 100q / capacity, 1e5q, 1e5capacity, 1e5slack,
            validation.annual[i], validation.independent.annual[i, 6], validation.multipliers[i],
            abs(slack) <= TOL_CAPACIDAD, max(q - capacity, 0.0)], delta[9:13], delta[15:16]))
        push!(caps, [year, setup.capacity_rows[i], validation.annual[i], capacity,
            validation.slacks[i], validation.multipliers[i], abs(validation.slacks[i]) <= TOL_CAPACIDAD])
    end
    escribir_csv(joinpath(folder, "control_y_capacidad_anual.csv"), ["year", "u_f", "k_ref_per_year", "k_f_per_year",
        "vaccinations_annual", "vaccinations_cumulative", "capacity", "slack", "capacity_utilization_percent",
        "vaccinations_per_100k", "capacity_per_100k", "slack_per_100k", "collocation_vaccinations",
        "independent_vaccinations", "capacity_multiplier", "capacity_active", "capacity_excess",
        "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J3_annual"], annual)
    escribir_csv(joinpath(folder, "multiplicadores_capacidad.csv"), ["year", "constraint_index", "delta_Q_collocation",
        "capacity", "slack_collocation", "signed_native_multiplier", "active"], caps)
    comparisons, contributions, events, reductions_ref, reductions_J2 = [], [], [], [], []
    baseline = only(filter(p -> p.name == "u_cero", policies)).replay.final
    old = only(filter(p -> p.name == "J2_aceptada", policies)).replay.final
    # Conserva la referencia J2 como una quinta política independiente en todas las tablas comparativas.
    for p in policies
        y = p.replay.final
        weighted = collect(PESOS) .* y[9:13]
        changes_ref, changes_J2 = baseline[9:14] - y[9:14], old[9:14] - y[9:14]
        push!(comparisons, vcat([p.name, y[16], sum(weighted), y[15], y[14]], y[9:13]))
        push!(contributions, vcat([p.name], weighted, y[15:16]))
        push!(reductions_ref, vcat([p.name], changes_ref, 100 .* changes_ref ./ baseline[9:14]))
        push!(reductions_J2, vcat([p.name], changes_J2, 100 .* changes_J2 ./ old[9:14]))
        rows = []
        # Mantiene ambos lados de las fronteras para comprobar continuidad y cambios de tasas.
        for (i, year) in enumerate(ANIOS)
            sol = p.replay.segmentos[i]
            delta = sol.u[end] - sol.u[1]
            push!(events, vcat([p.name, year, delta[14], sol.u[end][14]], delta[9:13], delta[15:16]))
            # El muestreo es solo una exportación de la solución densa, sin cambiar su escala matemática.
            for j in 0:200
                t = year - 2016 + j / 200
                z = sol(t)
                f = FIJOS.flujos_j2(t, z[1:8], p.replay.U[i], year, data)
                push!(rows, vcat([t, 2016 + t, year, p.replay.U[i], tasa_aplicada(year, p.replay.U[i], data)],
                    z, f.epidemiologicos, f.vacunacion))
            end
        end
        directory = joinpath(folder, p.name)
        mkdir(directory)
        escribir_csv(joinpath(directory, "trayectoria.csv"), vcat(["t", "calendar", "provider_year", "u_f", "k_f_per_year"],
            string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["Q_HPV_f", "Q_HPV_m", "Q_LSIL", "Q_HSIL", "Q_CC", "Q_vac", "penalty", "J3"],
            ["q_If", "q_Im", "q_L", "q_H", "q_C", "q_vac"]), rows)
    end
    escribir_csv(joinpath(folder, "comparacion_politicas.csv"), ["policy", "J", "epidemiological_cost", "control_penalty", "vaccinations", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC"], comparisons)
    escribir_csv(joinpath(folder, "contribuciones_costo.csv"), ["policy", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J"], contributions)
    names = ["HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "vaccinations"]
    header = vcat(["policy"], "reduction_" .* names, "reduction_percent_" .* names)
    escribir_csv(joinpath(folder, "reducciones_vs_referencia.csv"), header, reductions_ref)
    escribir_csv(joinpath(folder, "reducciones_vs_J2.csv"), header, reductions_J2)
    escribir_csv(joinpath(folder, "vacunaciones_y_eventos_anuales.csv"), ["policy", "year", "vaccinations_annual", "vaccinations_cumulative", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J_annual"], events)
    escribir_csv(joinpath(folder, "nodos_colocacion.csv"), vcat(["t"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z", "Q_vac"]),
        [vcat(result.T[i], result.X[i, :]) for i in eachindex(result.T)])
    escribir_csv(joinpath(folder, "etapas_colocacion.csv"), vcat(["t"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z", "Q_vac"]), eachrow(result.stages))
    escribir_csv(joinpath(folder, "variables_nlp_completo.csv"), ["index", "value"], [[i, value] for (i, value) in enumerate(result.full)])
    escribir_csv(joinpath(folder, "variables_nlp_reducido.csv"), ["index", "value", "lower", "upper"],
        [[i, value, setup.nlp.meta.lvar[i], setup.nlp.meta.uvar[i]] for (i, value) in enumerate(result.stats.solution)])
    escribir_csv(joinpath(folder, "mapa_variables.csv"), ["full_index", "reduced_index"], [[i, j] for (i, j) in enumerate(setup.reduction.map)])
    c = NM.cons(setup.nlp, result.stats.solution)
    escribir_csv(joinpath(folder, "restricciones_nlp.csv"), ["index", "value", "lower", "upper", "signed_native_multiplier"],
        [[i, value, setup.nlp.meta.lcon[i], setup.nlp.meta.ucon[i], result.stats.multipliers[i]] for (i, value) in enumerate(c)])
end

# Resuelve desde J2 y desde cero, exige convergencia de malla y repite la solución final antes de aceptarla.
function ejecutar_optimizacion(prior_folder)
    before = verificar_preservacion()
    before["accepted"] || error("Cambió una fuente protegida")
    previous = TOML.parsefile(joinpath(prior_folder, "validacion.toml"))
    previous["accepted"] && !previous["optimizer_used"] || error("Faltan pruebas previas aceptadas")
    data, archived = FIJOS.cargar_f1(), FIJOS.cargar_j1_preservado()
    BLAS.set_num_threads(1)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "resultados", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben ejecuciones")
    mkpath(folder)
    U0 = controles_j2()
    println("J3-E1: inicialización con la política J2 aceptada")
    primary = ejecutar_candidato(joinpath(folder, "malla_1_inicio_J2"), U0, 1, data, archived)
    println("J3-E1: inicialización alternativa desde cero")
    alternative = ejecutar_candidato(joinpath(folder, "malla_1_inicio_cero"), zeros(17), 1, data, archived)
    alternative.validation.accepted || error("Falló la solución desde cero")
    mesh_rows = [[1, primary.result.stats.iter, primary.validation.replay.final[16],
        primary.validation.metrics["node_state_error"], primary.validation.metrics["node_cost_error"],
        primary.validation.metrics["node_counter_error"], 0.0, 0.0, primary.validation.accepted]]
    last, chosen = primary, nothing
    # Refina integración, sin ampliar el número de controles, y conserva cada intento por separado.
    for k in (2, 4, 8)
        println("Verificando convergencia J3 con ", k, " pasos por año")
        current = ejecutar_candidato(joinpath(folder, "malla_" * string(k) * "_inicio_J2"), U0, k, data, archived)
        change_u = maximum(abs.(current.result.U - last.result.U))
        change_j = abs(current.validation.replay.final[16] - last.validation.replay.final[16])
        push!(mesh_rows, [k, current.result.stats.iter, current.validation.replay.final[16],
            current.validation.metrics["node_state_error"], current.validation.metrics["node_cost_error"],
            current.validation.metrics["node_counter_error"], change_u, change_j, current.validation.accepted])
        escribir_csv(joinpath(folder, "convergencia_mallas.csv"), ["subintervals_per_year", "iterations", "reintegrated_cost",
            "state_error", "cost_state_error", "counter_error", "control_change", "cost_change", "numerically_accepted"], mesh_rows)
        if current.validation.accepted && change_u <= 1e-6 && change_j <= TOL_COSTO
            chosen = current
            break
        end
        last = current
    end
    chosen === nothing && error("No se verificó convergencia de malla")
    println("Repitiendo desde la misma semilla de J2 en la malla aceptada")
    repeated = resolver(chosen.setup, copy(chosen.setup.nlp.meta.x0), joinpath(folder, "ipopt_repeticion.log"); print_level=0)
    result, validation = chosen.result, chosen.validation
    repeat_u = maximum(abs.(result.U - repeated.U))
    repeat_j = abs(result.stats.objective - repeated.stats.objective)
    alternative_u = maximum(abs.(result.U - alternative.result.U))
    alternative_j = abs(validation.replay.final[16] - alternative.validation.replay.final[16])
    checks = merge(copy(validation.checks), Dict("derivatives" => chosen.derivatives["accepted"],
        "mesh_convergence" => true,
        "optimizer_reproducibility" => repeated.stats.status == :first_order && repeat_u <= 1e-7 && repeat_j <= 1e-8,
        "alternative_zero_initialization" => alternative_u <= 1e-6 && alternative_j <= TOL_COSTO))
    report = Dict("accepted" => all(values(checks)), "global_optimality_claimed" => false, "checks" => checks,
        "metrics" => validation.metrics, "independent_metrics" => validation.policy.metrics,
        "accepted_subintervals_per_year" => chosen.setup.k, "B3" => B3,
        "capacity_tolerance" => TOL_CAPACIDAD, "cost_tolerance" => TOL_COSTO, "capacity_bounds_relaxed" => false,
        "initial_controls" => U0, "optimal_controls" => result.U, "initial_state" => data.raw["state_2024"],
        "terminal_state_free" => true, "J2_feasible_cost" => COSTO_J2_FACTIBLE,
        "J2_reference_results" => RESULTADOS_J2, "prevalidation_folder" => abspath(prior_folder),
        "repeated_control_error" => repeat_u, "repeated_cost_error" => repeat_j,
        "alternative_zero_control_error" => alternative_u, "alternative_zero_cost_error" => alternative_j,
        "signed_capacity_multipliers" => validation.multipliers,
        "capacity_slacks_collocation" => validation.slacks,
        "tol" => 1e-10, "max_iter" => 1000, "bound_relax_factor" => 0.0,
        "discretization" => "Gauss-Legendre 3; manual; exactly 17 annual controls")
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    report["accepted"] || error("No se acepta la solución J3")
    policies = [(name=name, label=label, replay=simular(fill(value, 17), data)) for (name, value, label) in
        (("u_menos1", -1.0, "No new vaccination"), ("u_cero", 0.0, "Reference"), ("u_mas1", 1.0, "Double reference rate"))]
    push!(policies, (name="J2_aceptada", label="J2 accepted", replay=simular(U0, data)))
    push!(policies, (name="J3_optimizada", label="J3 optimized", replay=validation.replay))
    guardar_resultados(folder, chosen, policies, data)
    report["figure_paths"] = generar_figuras(policies, result.U, data, stamp)
    report["preservation"] = verificar_preservacion()
    FIJOS.Tr4Configuracion.verificar_fuentes(data)
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    sources = vcat([joinpath(RAIZ_CONFIG, name) for name in readdir(RAIZ_CONFIG) if endswith(name, ".jl")],
        [joinpath(@__DIR__, name) for name in readdir(@__DIR__) if endswith(name, ".jl")],
        [joinpath(RAIZ_TR4, "configuracion_control", "J2", name) for name in
            ("configuracion_control.jl", "problema_optimo.jl", "discretizacion_optimizacion.jl", "datos_f1.jl", "datos_f1.toml")])
    escribir_toml(joinpath(folder, "fuentes.toml"), Dict("paths" => sources,
        "sha256" => [bytes2hex(sha256(read(path))) for path in sources],
        "julia_version" => string(VERSION), "OptimalControl_version" => string(pkgversion(OptimalControl)),
        "NLPModelsIpopt_version" => string(pkgversion(NLPModelsIpopt))))
    @testset "J3-E1: solución aceptada y capacidad anual" begin
        @test report["accepted"]
        @test !report["global_optimality_claimed"]
        @test report["preservation"]["accepted"]
        @test length(report["figure_paths"]) == 12
        @test length(validation.multipliers) == 17
        @test maximum(max.(-validation.slacks, 0.0)) <= TOL_CAPACIDAD
        # Expone cada comprobación física, de capacidad y de convergencia por separado.
        for passed in values(checks)
            @test passed
        end
        # Comprueba que todas las tablas nuevas sean rectangulares.
        for (directory, _, files) in walkdir(folder), name in filter(p -> endswith(p, ".csv"), files)
            lines = readlines(joinpath(directory, name))
            n = length(split(first(lines), ','))
            @test all(row -> length(split(row, ',')) == n, lines[2:end])
        end
    end
    println("J3-E1 aceptada: ", report["accepted"], "; J reintegrado=", validation.replay.final[16])
    println("Resultados: ", folder)
    return folder
end
