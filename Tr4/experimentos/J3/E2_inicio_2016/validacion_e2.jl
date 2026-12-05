# Separa validez científica J2 de factibilidad J3, que añade una restricción diferente.
function validar_politica(U, data, oracle)
    replay = simular(U, data)
    original = BASE.simular(U, data)
    validation = BASE.validar_e2(replay, simular(U, data), BASE.simular_independiente(U, oracle), data, oracle)
    equivalence = 0.0
    # Compara estados y contadores en interiores y extremos de los veinticinco años.
    for i in eachindex(ANIOS), j in 0:200
        t = i - 1 + j / 200
        equivalence = max(equivalence, maximum(abs.(replay.segmentos[i](t) - original.segmentos[i](t))))
    end
    capacity = [capacidad_anual(year, data) for year in ANIOS]
    annual = [s.u[end][14] - s.u[1][14] for s in replay.segmentos]
    independent = validation.annual[:, 6]
    physical = merge(copy(validation.checks), Dict("J2_J3_identical_policy" => equivalence <= 1e-10))
    checks = merge(copy(physical), Dict(
        "capacity_independent" => maximum(max.(independent - capacity, 0.0)) <= TOL_CAPACIDAD,
        "capacity_reintegrated" => maximum(max.(annual - capacity, 0.0)) <= TOL_CAPACIDAD))
    return (accepted=all(values(checks)), physical_accepted=all(values(physical)), replay=replay,
        checks=checks, physical_checks=physical, metrics=validation.metrics, independent=validation,
        annual=annual, capacity=capacity, equivalence_error=equivalence)
end

# Reproduce el diagnóstico de 2016 y prueba una semilla cero factible antes de ejecutar Ipopt.
function ejecutar_previa()
    verificar_preservacion()["accepted"] || error("Falló la preservación previa")
    data = BASE.cargar_f1()
    oracle = BASE.cargar_oraculo(data)
    old_report = TOML.parsefile(joinpath(RESULTADOS_J2, "validacion.toml"))
    old_report["accepted"] || error("La referencia J2-E2 no está aceptada")
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "validacion_previa", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben validaciones")
    mkpath(folder)
    policies, records = Dict{String,Any}(), Dict{String,Any}()
    expected = Dict("u_menos1" => Int[], "u_cero" => Int[], "u_mas1" => [2016, 2017], "J2_aceptada" => [2016])
    # Mantiene las cuatro políticas de J2; incumplir J3 no invalida sus resultados originales.
    for (name, U) in (("u_menos1", fill(-1.0, 25)), ("u_cero", zeros(25)),
        ("u_mas1", ones(25)), ("J2_aceptada", controles_j2()))
        println("Diagnóstico previo J3-E2: ", name)
        p = validar_politica(U, data, oracle)
        years = collect(ANIOS)[findall(p.annual .> p.capacity .+ TOL_CAPACIDAD)]
        p.physical_accepted && years == expected[name] || error("Diagnóstico no reproducido para $name")
        records[name] = p
        policies[name] = Dict("physical_validation_accepted" => p.physical_accepted,
            "feasible_for_J3" => p.accepted, "violation_years" => years,
            "checks" => p.checks, "physical_checks" => p.physical_checks, "metrics" => p.metrics,
            "J" => p.replay.final[16], "J2_J3_error" => p.equivalence_error,
            "annual_vaccinations" => p.annual, "capacities" => p.capacity,
            "annual_independent_vaccinations" => p.independent.annual[:, 6])
    end
    reference, old = records["u_cero"], records["J2_aceptada"]
    abs(reference.replay.final[16] - COSTO_REFERENCIA_FACTIBLE) <= 1e-10 || error("Cambió el costo de referencia")
    abs(old.replay.final[16] - COSTO_J2_BENCHMARK) <= 1e-10 || error("Cambió el costo J2")
    history = BASE.comprobar_previa(data, oracle, reference.replay)
    history["accepted"] || error("No se reproduce F1 histórico")
    setup = preparar_nlp(data, zeros(25); k=4)
    derivatives = comprobar_derivadas(setup)
    seed_errors = errores_factibilidad(setup, setup.nlp.meta.x0)
    # La política J2 se introduce solamente como diagnóstico en una copia, sin cambiar la semilla cero.
    infeasible_full = semilla_gl3!(setup.docp, controles_j2(), data, setup.cfg, 4; guardar=false).full
    old_nlp_errors = errores_factibilidad(setup, infeasible_full[setup.reduction.representatives])
    report = Dict("accepted" => derivatives["accepted"] && history["accepted"] && reference.accepted &&
        !old.accepted && max(seed_errors.constraints, seed_errors.bounds) <= 1e-8,
        "optimizer_used" => false, "policies" => policies, "history_F1" => history, "derivatives" => derivatives,
        "seed_controls" => zeros(25), "seed_constraint_violation" => seed_errors.constraints,
        "seed_bound_violation" => seed_errors.bounds, "seed_capacity_violation" => seed_errors.capacity,
        "J2_diagnostic_NLP_capacity_violation" => old_nlp_errors.capacity,
        "J2_used_as_feasible_seed" => false, "J2_remains_accepted_for_original_problem" => true,
        "initial_state" => data.raw["state_2016"], "intermediate_state_constraint" => false,
        "capacity_tolerance" => TOL_CAPACIDAD, "capacity_bounds_relaxed" => false,
        "preservation" => verificar_preservacion())
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    rows = [[year, reference.capacity[i], reference.annual[i], old.annual[i],
        max(old.annual[i] - old.capacity[i], 0.0)] for (i, year) in enumerate(ANIOS)]
    escribir_csv(joinpath(folder, "diagnostico_capacidad_J2.csv"), ["year", "capacity", "reference_vaccinations", "J2_vaccinations", "J2_excess"], rows)
    @testset "J3-E2: F1, equivalencia, diagnóstico y semilla factible" begin
        @test report["accepted"]
        @test report["preservation"]["accepted"]
        @test length(setup.capacity_rows) == 25
        @test length(unique(setup.reduction.annual)) == 25
        @test setup.nlp.meta.ncon == setup.collocation_rows + 25
        @test all(iszero, setup.nlp.meta.x0[setup.reduction.annual])
        @test setup.nlp.meta.ucon[setup.capacity_rows] == setup.capacities
        @test all(setup.nlp.meta.lvar[setup.reduction.annual] .== -1)
        @test all(setup.nlp.meta.uvar[setup.reduction.annual] .== 1)
        @test reference.accepted
        @test !old.accepted
        @test old_nlp_errors.capacity > 0.02
        @test old.capacity[1] ≈ 0.167322865917 atol=1e-12
        @test old.annual[1] ≈ 0.187340931598 atol=1e-12
        @test old.annual[1] - old.capacity[1] ≈ 0.020018065681 atol=1e-12
        @test referencia_anual(2017, data).c_nominal == 0.9921
        # No se exige factibilidad J3 a las políticas de comparación deliberadamente infactibles.
        for (name, p) in policies
            @test p["violation_years"] == expected[name]
            # Conserva todos los criterios epidemiológicos y contables de J2-E2.
            for passed in values(p["physical_checks"])
                @test passed
            end
        end
        # Contrasta las cinco comprobaciones de derivadas, incluidas las filas lineales de capacidad.
        for value in values(derivatives["metrics"])
            @test value <= 1e-10
        end
        # Verifica las veinticinco tasas y la ponderación única para las tres políticas constantes.
        for year in ANIOS
            r = referencia_anual(year, data)
            @test isfinite(r.k_ref)
            @test tasa_aplicada(year, -1, data) == 0
            @test tasa_aplicada(year, 0, data) == r.k_ref
            @test tasa_aplicada(year, 1, data) == 2r.k_ref
            @test -expm1(-r.k_ref) ≈ r.c_nominal * r.w atol=1e-15
        end
    end
    println("Validación previa J3-E2: ", folder)
    return folder
end

# Adapta a veinticinco años los criterios canónicos de J3, conservando sus tolerancias y balances.
function validar_solucion(result, setup, data, archived)
    policy = validar_politica(result.U, data, archived)
    replay, independent = policy.replay, policy.independent
    feasibility = errores_factibilidad(setup, result.stats.solution)
    state_error, cost_error, counter_error = 0.0, 0.0, 0.0
    # Contrasta todos los nodos, incluidos los interiores añadidos al refinar la malla.
    for (i, t) in enumerate(result.T)
        j = FIJOS.Tr4Configuracion.indice_anual(clamp(t, 0.0, 25.0), setup.cfg)
        exact = replay.segmentos[j](t)
        state_error = max(state_error, maximum(abs.(result.X[i, 1:8] - exact[1:8])))
        cost_error = max(cost_error, abs(result.X[i, 9] - exact[16]))
        counter_error = max(counter_error, abs(result.X[i, 10] - exact[14]))
    end
    annual = [result.X[j * setup.k + 1, 10] - result.X[(j - 1) * setup.k + 1, 10] for j in 1:25]
    multipliers = result.stats.multipliers[setup.capacity_rows]
    slacks = setup.capacities - annual
    checks = merge(copy(policy.checks), Dict("ipopt_converged" => result.stats.status == :first_order,
        "NLP_feasible" => max(feasibility.constraints, feasibility.bounds) <= 1e-8,
        "twenty_five_controls" => length(result.U) == 25 && length(unique(setup.reduction.annual)) == 25,
        "capacity_collocation" => maximum(max.(-slacks, 0.0)) <= TOL_CAPACIDAD,
        "capacity_counter_reintegration" => counter_error <= TOL_CAPACIDAD,
        "annual_counter_reintegration" => maximum(abs.(annual - policy.annual)) <= TOL_CAPACIDAD,
        "node_reintegration" => state_error <= TOL_ESTADO,
        "cost_state_reintegration" => cost_error <= TOL_COSTO,
        "mayer_independent_quadrature" => abs(result.stats.objective - independent.totals[8]) <= TOL_COSTO,
        "terminal_mayer" => abs(result.stats.objective - result.X[end, 9]) <= 1e-10,
        "no_worse_than_feasible_reference" => max(result.stats.objective, independent.totals[8]) <= COSTO_REFERENCIA_FACTIBLE + TOL_COSTO,
        "node_states_nonnegative" => minimum(result.X[:, 1:8]) >= -1e-10,
        "stage_states_nonnegative" => minimum(result.stages[:, 2:9]) >= -1e-10,
        "stage_populations" => max(maximum(abs.(sum(result.stages[:, 2:7]; dims=2) .- 1)),
            maximum(abs.(sum(result.stages[:, 8:9]; dims=2) .- 1))) <= 1e-9,
        "Q_initial_zero" => abs(result.X[1, 10]) <= 1e-10,
        "Q_monotone_nodes" => minimum(diff(result.X[:, 10])) >= -1e-12,
        "capacity_complementarity" => maximum(abs.(multipliers .* slacks)) <= 1e-8))
    metrics = Dict("optimizer_status" => string(result.stats.status), "optimizer_iterations" => result.stats.iter,
        "optimizer_primal_feasibility" => result.stats.primal_feas, "optimizer_dual_feasibility" => result.stats.dual_feas,
        "constraint_violation" => feasibility.constraints, "variable_bound_violation" => feasibility.bounds,
        "collocation_objective" => result.stats.objective, "reintegrated_cost" => replay.final[16],
        "independent_cost" => independent.totals[8], "node_state_error" => state_error,
        "node_cost_error" => cost_error, "node_counter_error" => counter_error,
        "annual_counter_error" => maximum(abs.(annual - policy.annual)),
        "mayer_quadrature_error" => abs(result.stats.objective - independent.totals[8]),
        "capacity_violation_collocation" => maximum(max.(-slacks, 0.0)),
        "capacity_violation_reintegration" => maximum(max.(policy.annual - setup.capacities, 0.0)),
        "capacity_violation_independent" => maximum(max.(independent.annual[:, 6] - setup.capacities, 0.0)),
        "minimum_capacity_slack" => minimum(slacks), "maximum_capacity_multiplier_absolute" => maximum(abs.(multipliers)),
        "capacity_complementarity" => maximum(abs.(multipliers .* slacks)),
        "minimum_node_state" => minimum(result.X[:, 1:8]), "minimum_stage_state" => minimum(result.stages[:, 2:9]),
        "active_capacity_count" => count(s -> s <= TOL_CAPACIDAD, slacks), "subintervals_per_year" => setup.k)
    return (accepted=all(values(checks)), checks=checks, metrics=metrics, policy=policy, replay=replay,
        annual=annual, slacks=slacks, multipliers=multipliers, independent=independent)
end
