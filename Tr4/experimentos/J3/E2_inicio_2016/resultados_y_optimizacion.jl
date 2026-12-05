# Ejecuta únicamente una semilla previamente verificada; conserva las opciones canónicas de Ipopt.
function ejecutar_candidato(folder, U0, k, data, oracle)
    mkdir(folder)
    setup = preparar_nlp(data, U0; k=k)
    derivatives = comprobar_derivadas(setup)
    derivatives["accepted"] || error("Fallaron las derivadas de J3-E2")
    initial = errores_factibilidad(setup, setup.nlp.meta.x0)
    max(initial.constraints, initial.bounds) <= 1e-8 || error("Se rechaza una inicialización infactible")
    escribir_toml(joinpath(folder, "entrada.toml"), Dict("initial_controls" => U0,
        "independent_controls" => length(ANIOS), "subintervals_per_year" => k,
        "tol" => 1e-10, "max_iter" => 1000, "bound_relax_factor" => 0.0, "backend" => "manual",
        "capacity_tolerance_for_validation" => TOL_CAPACIDAD, "capacity_bounds_relaxed" => false,
        "seed_constraint_violation" => initial.constraints, "seed_bound_violation" => initial.bounds,
        "seed_capacity_violation" => initial.capacity, "seed_newton_residual" => setup.newton_error,
        "derivatives" => derivatives))
    result = resolver(setup, copy(setup.nlp.meta.x0), joinpath(folder, "ipopt.log"))
    validation = validar_solucion(result, setup, data, oracle)
    guardar_candidato(folder, result, setup, validation, derivatives, U0)
    println("J3-E2: ", basename(folder), "; ", result.stats.status, "; J=", validation.replay.final[16],
        "; mínimo margen de capacidad=", minimum(validation.slacks), "; aceptado=", validation.accepted)
    result.stats.status == :first_order || error("Ipopt no convergió; revisar antes de continuar")
    return (result=result, setup=setup, validation=validation, derivatives=derivatives)
end

# Exporta las diferencias J2/J3 y el estado endógeno de 2024, distinguiendo factibilidad de costo.
function guardar_comparacion_e2(folder, chosen, policies, data)
    old = only(filter(p -> p.name == "J2_aceptada", policies)).replay
    new = chosen.validation.replay
    controls, states, feasibility = [], [], []
    # Compara los veinticinco controles, incluso los posteriores al primer año restringido.
    for (i, year) in enumerate(ANIOS)
        qo = old.segmentos[i].u[end][14] - old.segmentos[i].u[1][14]
        qn = new.segmentos[i].u[end][14] - new.segmentos[i].u[1][14]
        w = capacidad_anual(year, data)
        push!(controls, [year, old.U[i], new.U[i], new.U[i] - old.U[i], referencia_anual(year, data).k_ref,
            tasa_aplicada(year, old.U[i], data), tasa_aplicada(year, new.U[i], data),
            qo, qn, old.segmentos[i].u[end][14], new.segmentos[i].u[end][14],
            w, w - qo, w - qn, 100qo / w, 100qn / w, chosen.validation.multipliers[i]])
    end
    # El corte de 2024 es la salida de 2023; nunca se utiliza como condición intermedia del NLP.
    for p in policies
        push!(states, vcat([p.name], p.replay.segmentos[8].u[end][1:8]))
        annual = [s.u[end][14] - s.u[1][14] for s in p.replay.segmentos]
        caps = [capacidad_anual(year, data) for year in ANIOS]
        years = collect(ANIOS)[findall(annual .> caps .+ TOL_CAPACIDAD)]
        push!(feasibility, [p.name, isempty(years), join(years, ';'), maximum(max.(annual - caps, 0.0))])
    end
    escribir_csv(joinpath(folder, "comparacion_control_J2_J3.csv"), ["year", "u_J2", "u_J3", "delta_u",
        "k_ref", "k_J2", "k_J3", "vaccinations_J2", "vaccinations_J3", "cumulative_J2", "cumulative_J3",
        "capacity", "slack_J2", "slack_J3", "utilization_percent_J2", "utilization_percent_J3", "capacity_multiplier"], controls)
    escribir_csv(joinpath(folder, "estados_2024.csv"), vcat(["policy"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS))), states)
    escribir_csv(joinpath(folder, "factibilidad_politicas.csv"), ["policy", "feasible_for_J3", "violation_years", "maximum_excess"], feasibility)
end

# Resuelve desde cero, contrasta cuatro y ocho pasos por año y repite la malla final.
function ejecutar_optimizacion(prior_folder)
    verificar_preservacion()["accepted"] || error("Cambió un archivo protegido")
    prior = TOML.parsefile(joinpath(prior_folder, "validacion.toml"))
    prior["accepted"] && !prior["optimizer_used"] && !prior["J2_used_as_feasible_seed"] || error("Falta validación previa aceptada")
    data = BASE.cargar_f1()
    oracle = BASE.cargar_oraculo(data)
    reference = simular(zeros(25), data)
    abs(reference.final[16] - COSTO_REFERENCIA_FACTIBLE) <= 1e-10 || error("Cambió la referencia factible")
    BLAS.set_num_threads(1)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "resultados", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben ejecuciones")
    mkpath(folder)
    rows, chosen, previous = [], nothing, nothing
    # Cada optimización comienza desde veinticinco ceros, sin recortar la política infactible J2.
    for k in (4, 8, 16)
        println("J3-E2: GL3 con ", k, " pasos/año y 25 controles; inicialización cero")
        current = ejecutar_candidato(joinpath(folder, "malla_" * string(k) * "_inicio_cero"), zeros(25), k, data, oracle)
        du = previous === nothing ? Inf : maximum(abs.(current.result.U - previous.result.U))
        dj = previous === nothing ? Inf : abs(current.validation.replay.final[16] - previous.validation.replay.final[16])
        push!(rows, [k, 25k, 25, current.result.stats.iter, current.result.stats.objective,
            current.validation.replay.final[16], current.validation.metrics["node_state_error"],
            current.validation.metrics["node_cost_error"], current.validation.metrics["node_counter_error"],
            current.validation.metrics["capacity_violation_independent"], du, dj, current.validation.accepted])
        escribir_csv(joinpath(folder, "convergencia_mallas.csv"), ["subintervals_per_year", "intervals", "independent_controls",
            "iterations", "mayer_cost", "reintegrated_cost", "state_error", "cost_state_error", "counter_error",
            "independent_capacity_violation", "control_change", "cost_change", "numerically_accepted"], rows)
        if previous !== nothing && current.validation.accepted && du <= 1e-6 && dj <= TOL_COSTO
            chosen = current
            break
        end
        previous = current
    end
    chosen === nothing && error("No se acepta J3-E2 sin convergencia de malla")
    result, setup, validation = chosen.result, chosen.setup, chosen.validation
    println("Repitiendo la malla final desde la misma semilla cero")
    repeated = resolver(setup, copy(setup.nlp.meta.x0), joinpath(folder, "ipopt_repeticion.log"); print_level=0)
    du = maximum(abs.(result.U - repeated.U))
    dj = abs(result.stats.objective - repeated.stats.objective)
    checks = merge(copy(validation.checks), Dict("derivatives" => chosen.derivatives["accepted"],
        "mesh_convergence" => true, "optimizer_reproducibility" => repeated.stats.status == :first_order && du <= 1e-7 && dj <= 1e-8))
    active_years = collect(ANIOS)[findall(abs.(validation.slacks) .<= TOL_CAPACIDAD)]
    report = Dict("accepted" => all(values(checks)), "checks" => checks, "metrics" => validation.metrics,
        "independent_metrics" => validation.policy.metrics, "global_optimality_claimed" => false,
        "accepted_subintervals_per_year" => setup.k, "initial_controls" => zeros(25),
        "initial_state" => data.raw["state_2016"], "optimal_controls" => result.U,
        "state_2024_endogenous" => validation.replay.segmentos[8].u[end][1:8],
        "intermediate_state_constraint" => false, "terminal_state_free" => true,
        "active_capacity_years" => active_years, "capacity_slacks_collocation" => validation.slacks,
        "signed_capacity_multipliers" => validation.multipliers,
        "B3" => B3, "capacity_tolerance" => TOL_CAPACIDAD, "cost_tolerance" => TOL_COSTO,
        "capacity_bounds_relaxed" => false, "repeated_control_error" => du, "repeated_cost_error" => dj,
        "feasible_reference_cost" => COSTO_REFERENCIA_FACTIBLE, "J2_benchmark_cost" => COSTO_J2_BENCHMARK,
        "J2_benchmark_feasible_for_J3" => false, "J2_used_as_feasible_seed" => false,
        "J2_reference_results" => RESULTADOS_J2, "prevalidation_folder" => abspath(prior_folder),
        "discretization" => "Gauss-Legendre 3; manual; exactly 25 annual controls",
        "tol" => 1e-10, "max_iter" => 1000, "bound_relax_factor" => 0.0)
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    report["accepted"] || error("No se acepta la optimización J3-E2")
    policies = [(name=name, label=label, replay=simular(fill(value, 25), data)) for (name, value, label) in
        (("u_menos1", -1.0, "No new vaccination"), ("u_cero", 0.0, "Reference (feasible)"),
        ("u_mas1", 1.0, "Double rate (infeasible)"))]
    push!(policies, (name="J2_aceptada", label="J2 optimum (infeasible)", replay=simular(controles_j2(), data)))
    push!(policies, (name="J3_optimizada", label="J3 optimized", replay=validation.replay))
    guardar_resultados(folder, chosen, policies, data)
    guardar_comparacion_e2(folder, chosen, policies, data)
    report["figure_paths"] = generar_figuras(policies, result.U, data, stamp)
    report["preservation"] = verificar_preservacion()
    BASE.Tr4Configuracion.verificar_fuentes(data)
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    sources = vcat([joinpath(@__DIR__, name) for name in readdir(@__DIR__) if endswith(name, ".jl")],
        [joinpath(RAIZ_CONFIG, name) for name in readdir(RAIZ_CONFIG) if endswith(name, ".jl")],
        [joinpath(E1_J3, name) for name in ("j3_e1.jl", "validacion.jl", "resultados_y_optimizacion.jl", "figuras.jl")],
        [joinpath(E2_J2, name) for name in ("j2_e2.jl", "validacion_e2.jl", "reutilizacion.jl")])
    escribir_toml(joinpath(folder, "fuentes.toml"), Dict("paths" => sources,
        "sha256" => [bytes2hex(sha256(read(path))) for path in sources], "julia_version" => string(VERSION),
        "OptimalControl_version" => string(pkgversion(OptimalControl)), "NLPModelsIpopt_version" => string(pkgversion(NLPModelsIpopt))))
    @testset "J3-E2: solución, capacidad y validación independiente" begin
        @test report["accepted"]
        @test report["preservation"]["accepted"]
        @test !report["global_optimality_claimed"]
        @test !report["J2_used_as_feasible_seed"]
        @test length(result.U) == 25
        @test length(report["figure_paths"]) == 12
        @test length(validation.multipliers) == 25
        @test result.stats.objective <= COSTO_REFERENCIA_FACTIBLE + TOL_COSTO
        # Mantiene todos los criterios de integración, restricciones y convergencia.
        for passed in values(checks)
            @test passed
        end
        # Valida las nuevas tablas y las de cada candidato sin recalcular resultados históricos.
        for (directory, _, files) in walkdir(folder), name in filter(p -> endswith(p, ".csv"), files)
            lines = readlines(joinpath(directory, name))
            n = length(split(first(lines), ','))
            @test all(row -> length(split(row, ',')) == n, lines[2:end])
        end
    end
    println("J3-E2 aceptada: ", report["accepted"], "; J reintegrado=", validation.replay.final[16])
    println("Capacidades activas: ", active_years)
    println("Resultados: ", folder)
    return folder
end
