# Calcula las violaciones nativas sin introducir tolerancias en las cotas físicas.
function errores_factibilidad(setup, vector)
    nlp = setup.nlp
    c = NM.cons(nlp, vector)
    constraints = max(maximum(max.(nlp.meta.lcon - c, 0.0)), maximum(max.(c - nlp.meta.ucon, 0.0)))
    bounds = max(maximum(max.(nlp.meta.lvar - vector, 0.0)), maximum(max.(vector - nlp.meta.uvar, 0.0)))
    capacity = maximum(max.(c[setup.capacity_rows] - setup.capacities, 0.0))
    return (constraints=constraints, bounds=bounds, capacity=capacity, values=c)
end

# Compara J3 con J2, Tsit5 y las cuadraturas originales para una política idéntica.
function validar_politica(U, data, archived)
    replay = simular(U, data)
    original = FIJOS.simular(U, data)
    validation = FIJOS.validar_politica(replay, simular(U, data), FIJOS.simular_independiente(U, archived), data, archived)
    equivalence = 0.0
    # Incluye interiores y ambos extremos de los diecisiete años.
    for i in 1:17, j in 0:200
        t = 7.0 + i + j / 200
        equivalence = max(equivalence, maximum(abs.(replay.segmentos[i](t) - original.segmentos[i](t))))
    end
    capacity = [capacidad_anual(year, data) for year in ANIOS]
    annual = [s.u[end][14] - s.u[1][14] for s in replay.segmentos]
    independent = validation.annual[:, 6]
    checks = merge(copy(validation.checks), Dict("J2_J3_identical_policy" => equivalence <= 1e-10,
        "capacity_independent" => maximum(max.(independent - capacity, 0.0)) <= TOL_CAPACIDAD,
        "capacity_reintegrated" => maximum(max.(annual - capacity, 0.0)) <= TOL_CAPACIDAD))
    return (accepted=all(values(checks)), replay=replay, checks=checks, metrics=validation.metrics,
        independent=validation, annual=annual, capacity=capacity, equivalence_error=equivalence)
end

# Prueba la equivalencia científica y las diecisiete restricciones antes de llamar a Ipopt.
function ejecutar_previa()
    verificar_preservacion()["accepted"] || error("Falló la preservación previa")
    data, archived = FIJOS.cargar_f1(), FIJOS.cargar_j1_preservado()
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl()
    J2report = TOML.parsefile(joinpath(RESULTADOS_J2, "validacion.toml"))
    J2report["accepted"] || error("J2 no está aceptado")
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "validacion_previa", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben validaciones")
    mkpath(folder)
    policies, derivatives, summary = Dict{String,Any}(), nothing, []
    seedsetup = nothing
    # Mantiene los tres controles fijos y la política J2 aceptada como referencias independientes.
    for (name, U) in (("u_menos1", fill(-1.0, 17)), ("u_cero", zeros(17)),
        ("u_mas1", ones(17)), ("J2_aceptada", controles_j2()))
        println("Validando equivalencia y capacidad J3: ", name)
        p = validar_politica(U, data, archived)
        p.accepted || error("Falló la política previa $name: $(p.checks)")
        policies[name] = Dict("accepted" => p.accepted, "checks" => p.checks, "metrics" => p.metrics,
            "J" => p.replay.final[16], "vaccinations" => p.replay.final[14],
            "J2_J3_max_error" => p.equivalence_error, "annual_vaccinations" => p.annual,
            "annual_capacity" => p.capacity, "annual_independent_vaccinations" => p.independent.annual[:, 6])
        push!(summary, [name, p.replay.final[16], p.equivalence_error, maximum(p.annual ./ p.capacity), minimum(p.capacity - p.annual)])
        if name == "J2_aceptada"
            abs(p.replay.final[16] - COSTO_J2_FACTIBLE) <= 1e-10 || error("Cambió el costo J2 guardado")
            seedsetup = preparar_nlp(data, U)
            derivatives = comprobar_derivadas(seedsetup)
            seed_errors = errores_factibilidad(seedsetup, seedsetup.nlp.meta.x0)
            policies[name]["NLP_seed_constraint_violation"] = seed_errors.constraints
            policies[name]["NLP_seed_bound_violation"] = seed_errors.bounds
            policies[name]["NLP_seed_capacity_violation"] = seed_errors.capacity
            policies[name]["NLP_seed_capacity_slacks"] = seedsetup.capacities - seed_errors.values[seedsetup.capacity_rows]
            max(seed_errors.constraints, seed_errors.bounds) <= 1e-8 || error("La semilla J2 no es factible en el NLP J3")
            # Contrasta el campo Mayer original en todas las etapas interiores anuales.
            for year in ANIOS, fraction in (0.1127016653792583, 0.5, 0.8872983346207417)
                t = year - 2016 + fraction
                state = vcat(p.replay.segmentos[year - 2023](t)[1:8], 0.0, 0.0)
                a = dinamica_mayer_j3(t, state, U[year - 2023], data, cfg)
                b = J2.dinamica_mayer(t, state[1:9], U[year - 2023], data, cfg)
                @test a[1:9] == b
                @test a[10] == tasa_aplicada(year, U[year - 2023], data) * state[1]
            end
        end
    end
    alternative = preparar_nlp(data, zeros(17))
    alt_errors = errores_factibilidad(alternative, alternative.nlp.meta.x0)
    report = Dict("accepted" => all(p["accepted"] for p in values(policies)) && derivatives["accepted"] &&
        max(alt_errors.constraints, alt_errors.bounds) <= 1e-8,
        "optimizer_used" => false, "policies" => policies, "derivatives" => derivatives,
        "zero_seed_constraint_violation" => alt_errors.constraints, "zero_seed_capacity_violation" => alt_errors.capacity,
        "capacity_tolerance" => TOL_CAPACIDAD, "capacity_bounds_relaxed" => false,
        "preservation" => verificar_preservacion())
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    escribir_csv(joinpath(folder, "equivalencia_politicas.csv"), ["policy", "J", "J2_J3_error", "max_capacity_ratio", "minimum_slack"], summary)
    @testset "J3-E1: equivalencia, contador y NLP antes de optimizar" begin
        @test report["accepted"]
        @test report["preservation"]["accepted"]
        @test seedsetup.nlp.meta.ncon == seedsetup.collocation_rows + 17
        @test length(unique(seedsetup.reduction.annual)) == 17
        @test all(seedsetup.nlp.meta.lvar[seedsetup.reduction.annual] .== -1)
        @test all(seedsetup.nlp.meta.uvar[seedsetup.reduction.annual] .== 1)
        @test seedsetup.nlp.meta.ucon[seedsetup.capacity_rows] == seedsetup.capacities
        @test seedsetup.nlp.meta.x0[seedsetup.reduction.annual] == controles_j2()
        @test all(iszero, alternative.nlp.meta.x0[alternative.reduction.annual])
        # Conserva los criterios originales de las cuatro políticas y las nuevas capacidades.
        for p in values(policies), passed in values(p["checks"])
            @test passed
        end
        # Comprueba las cinco comparaciones independientes de derivadas dispersas.
        for value in values(derivatives["metrics"])
            @test value <= 1e-10
        end
    end
    println("Validación previa: ", folder)
    return folder
end

# Valida solución, contador nodal, incrementos y multiplicadores sin sustituir el límite físico.
function validar_solucion(result, setup, data, archived)
    policy = validar_politica(result.U, data, archived)
    replay, independent = policy.replay, policy.independent
    feasibility = errores_factibilidad(setup, result.stats.solution)
    state_error, cost_error, counter_error = 0.0, 0.0, 0.0
    # Contrasta todos los nodos, incluidos los interiores añadidos al refinar la malla.
    for (i, t) in enumerate(result.T)
        j = FIJOS.Tr4Configuracion.indice_anual(clamp(t, 8.0, 25.0), setup.cfg)
        exact = replay.segmentos[j](t)
        state_error = max(state_error, maximum(abs.(result.X[i, 1:8] - exact[1:8])))
        cost_error = max(cost_error, abs(result.X[i, 9] - exact[16]))
        counter_error = max(counter_error, abs(result.X[i, 10] - exact[14]))
    end
    annual = [result.X[j * setup.k + 1, 10] - result.X[(j - 1) * setup.k + 1, 10] for j in 1:17]
    multipliers = result.stats.multipliers[setup.capacity_rows]
    slacks = setup.capacities - annual
    checks = merge(copy(policy.checks), Dict("ipopt_converged" => result.stats.status == :first_order,
        "NLP_feasible" => max(feasibility.constraints, feasibility.bounds) <= 1e-8,
        "seventeen_controls" => length(result.U) == 17 && length(unique(setup.reduction.annual)) == 17,
        "capacity_collocation" => maximum(max.(-slacks, 0.0)) <= TOL_CAPACIDAD,
        "capacity_counter_reintegration" => counter_error <= TOL_CAPACIDAD,
        "annual_counter_reintegration" => maximum(abs.(annual - policy.annual)) <= TOL_CAPACIDAD,
        "node_reintegration" => state_error <= TOL_ESTADO,
        "cost_state_reintegration" => cost_error <= TOL_COSTO,
        "mayer_independent_quadrature" => abs(result.stats.objective - independent.totals[8]) <= TOL_COSTO,
        "terminal_mayer" => abs(result.stats.objective - result.X[end, 9]) <= 1e-10,
        "no_worse_than_feasible_J2" => max(result.stats.objective, independent.totals[8]) <= COSTO_J2_FACTIBLE + TOL_COSTO,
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
