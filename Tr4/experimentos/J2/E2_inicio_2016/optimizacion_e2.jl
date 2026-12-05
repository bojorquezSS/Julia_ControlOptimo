module OptimizacionJ2E2
using OptimalControl, NLPModelsIpopt, ForwardDiff, LinearAlgebra, SparseArrays, TOML, SHA, Dates, Test
include("j2_e2.jl")
const FIJOS = Tr4J2E2
const CD = OptimalControl.CTDirect
const NM = CD.NLPModels
const AD = Base.get_extension(CD, :CTDirectExtADNLP).ADNLPModels
const RAIZ_TR4 = FIJOS.RAIZ_TR4
const RAIZ_FIGURAS = joinpath(RAIZ_TR4, "figuras", "J2", "E2_inicio_2016")
const TOL_COSTO, TOL_ESTADO = 1e-7, 1e-7
const escribir_csv, escribir_toml = FIJOS.escribir_csv, FIJOS.escribir_toml
const reutilizar_funciones = FIJOS.reutilizar_funciones
const FUENTES_REUTILIZADAS = [joinpath(RAIZ_TR4, "configuracion_control", "J2", name) for name in
    ("configuracion_control.jl", "problema_optimo.jl", "discretizacion_optimizacion.jl", "datos_f1.jl", "datos_f1.toml")]

# Reutiliza el solver exacto de J2 y la identificación anual y derivadas ya verificadas en J1-E2.
reutilizar_funciones(@__MODULE__, FUENTES_REUTILIZADAS[3], (:resolver,))
reutilizar_funciones(@__MODULE__, FUENTES_REUTILIZADAS[2], (:dinamica_mayer,))
reutilizar_funciones(@__MODULE__, joinpath(RAIZ_TR4, "experimentos", "J1", "refinamiento_E2", "refinar_e2.jl"),
    (:mapa_anual, :patrones_reducidos, :reducir_nlp, :probar_reduccion))
reutilizar_funciones(@__MODULE__, joinpath(FIJOS.E1, "optimizacion", "validacion_y_resultados.jl"), (:guardar_tablas,))

# Recupera un escalar de la interfaz original de OptimalControl.
escalar(u) = u isa Number ? u : only(u)

# Obtiene el campo Mayer directamente de los contadores canónicos, sin duplicar ecuaciones ni pesos.
function dinamica_e2(t, y, control, data)
    u = escalar(control)
    year = 2016 + min(floor(Int, t), 24)
    par = (data=data, year=year, u=u, k_f=(1 + u) * FIJOS.referencia_anual(year, data).k_ref,
        parametros=FIJOS.parametros_control(data; annual_year=year))
    dy = Vector{promote_type(eltype(y), typeof(u))}(undef, 16)
    FIJOS.CORE.dinamica_diagnostica!(dy, y, par, t)
    return vcat(dy[1:8], dy[16])
end

# Adapta únicamente inicio y horizonte: ocho estados físicos, contador Mayer y terminal libre.
function construir_problema_e2(data)
    initial = vcat(data.raw["state_2016"], 0.0)
    rhs = (t, x, u) -> dinamica_e2(t, x, u, data)
    return @def begin
        t ∈ [0.0, 25.0], time
        x = (Sf, Vf, If, L, H, Cf, Sm, Im, z) ∈ R^9, state
        u ∈ R, control
        x(0.0) == initial
        Sf(t) ≥ 0
        Vf(t) ≥ 0
        If(t) ≥ 0
        L(t) ≥ 0
        H(t) ≥ 0
        Cf(t) ≥ 0
        Sm(t) ≥ 0
        Im(t) ≥ 0
        -1 ≤ u(t) ≤ 1
        ẋ(t) == rhs(t, x(t), u(t))
        z(25.0) → min
    end
end

# Construye la transcripción GL3 y reduce a veinticinco controles compartidos por año.
function preparar_e2(data, k, baseline)
    k in (1, 2, 4, 8) || error("Subdivisión no prevista")
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl(año_inicio=2016)
    initial_state = t -> begin
        tau = clamp(t, 0.0, 25.0)
        i = FIJOS.Tr4Configuracion.indice_anual(tau, cfg)
        y = baseline.segmentos[i](tau)
        vcat(y[1:8], y[16])
    end
    docp = CD.direct_transcription(construir_problema_e2(data), :adnlp, :ipopt;
        time_grid=collect(range(0.0, 25.0; length=25k + 1)), disc_method=:gauss_legendre_3,
        adnlp_backend=:manual, init=(state=initial_state, control=t -> 0.0))
    nlp, reduction = reducir_nlp(docp, k)
    derivatives = probar_reduccion(nlp, docp, reduction)
    all(nlp.meta.lvar[reduction.annual] .== -1) && all(nlp.meta.uvar[reduction.annual] .== 1) || error("Cotas alteradas")
    all(iszero, nlp.meta.x0[reduction.annual]) || error("La inicialización debe ser cero")
    return (docp=docp, nlp=nlp, reduction=reduction, k=k, derivatives=derivatives)
end

# Reconstruye estados y etapas originales a partir del NLP con controles identificados exactamente.
function extraer_solucion(setup, stats)
    docp, reduction = setup.docp, setup.reduction
    full = stats.solution[reduction.map]
    T = CD.get_time_grid(full, docp)
    X = reduce(vcat, [permutedims(collect(CD.get_OCP_state_at_time_step(full, docp, i))) for i in eachindex(T)])
    U = copy(stats.solution[reduction.annual])
    rows = []
    disc = CD.disc_model(docp)
    # Usa la matriz de Butcher de la misma transcripción, sin interpolar las etapas internas.
    for i in 1:25setup.k, j in 1:disc.stage
        state = collect(CD.get_OCP_state_at_time_step(full, docp, i))
        h = T[i + 1] - T[i]
        # Reconstruye cada etapa a partir de las derivadas del NLP.
        for l in 1:disc.stage
            state .+= h * disc.butcher_a[j, l] .* CD.get_stagevars_at_time_step(full, docp, i, l)
        end
        push!(rows, vcat(T[i] + h * disc.butcher_c[j], state))
    end
    return (U=U, T=T, X=X, stages=reduce(vcat, permutedims.(rows)), full=full, stats=stats)
end

# Contrasta todos los nodos y etapas con reintegración y cuadratura independientes.
function validar_candidato(result, setup, data, oracle, baseline)
    replay = FIJOS.simular(result.U, data)
    policy = FIJOS.validar_e2(replay, FIJOS.simular(result.U, data),
        FIJOS.simular_independiente(result.U, oracle), data, oracle)
    state_error, cost_error = 0.0, 0.0
    # Conserva las fronteras anuales y también todos los nodos de la malla refinada.
    for (i, t) in enumerate(result.T)
        j = min(max(floor(Int, t) + 1, 1), 25)
        exact = replay.segmentos[j](t)
        state_error = max(state_error, maximum(abs.(result.X[i, 1:8] - exact[1:8])))
        cost_error = max(cost_error, abs(result.X[i, 9] - exact[16]))
    end
    constraints = NM.cons(setup.nlp, result.stats.solution)
    primal = max(maximum(max.(setup.nlp.meta.lcon - constraints, 0.0)), maximum(max.(constraints - setup.nlp.meta.ucon, 0.0)))
    bounds = max(maximum(max.(setup.nlp.meta.lvar - result.stats.solution, 0.0)), maximum(max.(result.stats.solution - setup.nlp.meta.uvar, 0.0)))
    shared = [only(CD.get_OCP_control_at_time_step(result.full, setup.docp, i)) for i in 1:25setup.k]
    shared_error = maximum(abs.(shared - repeat(result.U; inner=setup.k)))
    popf = maximum(abs.(sum(result.stages[:, 2:7]; dims=2) .- 1))
    popm = maximum(abs.(sum(result.stages[:, 8:9]; dims=2) .- 1))
    terminal = abs(result.stats.objective - policy.totals[8])
    checks = Dict("ipopt_converged" => result.stats.status == :first_order,
        "NLP_feasible" => max(primal, bounds) <= 1e-8,
        "twenty_five_annual_controls" => length(result.U) == 25 && length(unique(setup.reduction.annual)) == 25 && shared_error == 0,
        "control_bounds" => all(u -> -1 <= u <= 1, result.U),
        "nodes_nonnegative" => minimum(result.X[:, 1:8]) >= -1e-10,
        "stages_nonnegative" => minimum(result.stages[:, 2:9]) >= -1e-10,
        "stages_populations" => max(popf, popm) <= 1e-9,
        "node_reintegration" => state_error <= TOL_ESTADO,
        "cost_state_reintegration" => cost_error <= TOL_COSTO,
        "terminal_quadrature" => terminal <= TOL_COSTO,
        "terminal_mayer" => abs(result.stats.objective - result.X[end, 9]) <= 1e-10,
        "no_worse_than_E2_reference" => policy.totals[8] <= baseline.final[16] + TOL_COSTO,
        "independent_policy" => policy.accepted)
    metrics = Dict("optimizer_status" => string(result.stats.status), "optimizer_iterations" => result.stats.iter,
        "optimizer_primal_feasibility" => result.stats.primal_feas, "optimizer_dual_feasibility" => result.stats.dual_feas,
        "constraint_violation" => primal, "variable_bound_violation" => bounds,
        "collocation_objective" => result.stats.objective, "reintegrated_cost" => replay.final[16],
        "independent_cost" => policy.totals[8], "reference_cost_E2" => baseline.final[16],
        "terminal_quadrature_error" => terminal, "node_state_error" => state_error, "node_cost_error" => cost_error,
        "minimum_node_state" => minimum(result.X[:, 1:8]), "minimum_stage_state" => minimum(result.stages[:, 2:9]),
        "stage_population_f_error" => popf, "stage_population_m_error" => popm,
        "shared_control_error" => shared_error, "subintervals_per_year" => setup.k,
        "cost_acceptance_tolerance" => TOL_COSTO, "state_acceptance_tolerance" => TOL_ESTADO)
    return (accepted=all(values(checks)), checks=checks, metrics=metrics, replay=replay, fixed=policy)
end

# Verifica estacionariedad del costo reintegrado usando diferencias centrales o unilaterales dentro de las cotas.
function gradiente_independiente(U, data)
    h = 1e-4
    gradient = zeros(25)
    f0 = FIJOS.simular(U, data).final[16]
    # Perturba un año a la vez y nunca introduce nuevos grados de libertad en el control.
    for i in eachindex(U)
        a, b = copy(U), copy(U)
        if U[i] - h >= -1 && U[i] + h <= 1
            a[i] += h
            b[i] -= h
            gradient[i] = (FIJOS.simular(a, data).final[16] - FIJOS.simular(b, data).final[16]) / (2h)
        else
            s = U[i] + 2h <= 1 ? 1 : -1
            a[i] += s * h
            b[i] += 2s * h
            gradient[i] = s * (-3f0 + 4FIJOS.simular(a, data).final[16] - FIJOS.simular(b, data).final[16]) / (2h)
        end
    end
    return gradient
end

# Exige validación previa, estudia las mallas sin relajar tolerancias y exporta solo una solución aceptada.
function ejecutar(fixed_folder)
    before = FIJOS.verificar_preservacion()
    before["accepted"] || error("Falló la preservación previa")
    previous = TOML.parsefile(joinpath(fixed_folder, "validacion.toml"))
    previous["accepted"] && !previous["optimizer_used"] || error("Faltan controles fijos aceptados")
    BLAS.set_num_threads(1)
    data = FIJOS.cargar_f1()
    oracle = FIJOS.cargar_oraculo(data)
    baseline = FIJOS.simular(zeros(25), data)
    abs(baseline.final[16] - previous["reference_cost"]) <= 1e-10 || error("Cambió la referencia E2")
    FIJOS.comprobar_previa(data, oracle, baseline)["accepted"] || error("Cambió la historia F1")
    cfg_e1 = FIJOS.Tr4Configuracion.ConfiguracionControl()
    @test dinamica_e2(9.5, vcat(data.raw["state_2024"], 0.0), 0.1, data) ≈
        dinamica_mayer(9.5, vcat(data.raw["state_2024"], 0.0), 0.1, data, cfg_e1) atol=1e-14
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "optimizacion", "resultados", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben resultados")
    mkpath(folder)
    mesh_rows, candidates = [], []
    chosen = nothing
    # La malla anual se conserva como diagnóstico; dos y cuatro pasos verifican convergencia manteniendo 25 controles.
    for k in (1, 2, 4, 8)
        k == 8 && chosen !== nothing && break
        println("Preparando J2-E2: GL3 con ", k, " subintervalos/año; 25 controles desde cero")
        directory = joinpath(folder, "malla_" * string(k))
        mkdir(directory)
        setup = preparar_e2(data, k, baseline)
        escribir_toml(joinpath(directory, "entrada.toml"), Dict("independent_controls" => 25,
            "subintervals_per_year" => k, "initial_controls" => zeros(25), "backend" => "manual",
            "tol" => 1e-10, "max_iter" => 1000, "bound_relax_factor" => 0.0,
            "derivatives" => setup.derivatives, "reference_cost_E2" => baseline.final[16]))
        result = resolver(setup, copy(setup.nlp.meta.x0), joinpath(directory, "ipopt.log"))
        validation = validar_candidato(result, setup, data, oracle, baseline)
        change = isempty(candidates) ? Inf : maximum(abs.(result.U - candidates[end].result.U))
        cost_change = isempty(candidates) ? Inf : abs(validation.replay.final[16] - candidates[end].validation.replay.final[16])
        converged = k >= 4 && change <= 1e-6 && cost_change <= TOL_COSTO
        report = Dict("accepted_numerically" => validation.accepted, "mesh_converged" => converged,
            "checks" => validation.checks, "metrics" => validation.metrics,
            "independent_checks" => validation.fixed.checks, "independent_metrics" => validation.fixed.metrics,
            "max_control_change_previous_mesh" => change, "cost_change_previous_mesh" => cost_change)
        escribir_toml(joinpath(directory, "validacion.toml"), report)
        escribir_csv(joinpath(directory, "control_anual.csv"), ["year", "u_f"], [[year, result.U[i]] for (i, year) in enumerate(FIJOS.ANIOS)])
        escribir_csv(joinpath(directory, "nodos_colocacion.csv"), vcat(["t"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS)), ["z"]), [vcat(result.T[i], result.X[i, :]) for i in eachindex(result.T)])
        push!(mesh_rows, [k, length(result.T) - 1, 25, string(result.stats.status), result.stats.iter,
            result.stats.objective, validation.replay.final[16], validation.metrics["node_state_error"],
            validation.metrics["node_cost_error"], change, cost_change, validation.accepted, converged])
        push!(candidates, (result=result, validation=validation, setup=setup))
        println("Malla ", k, ": J2=", validation.replay.final[16], "; error estado=", validation.metrics["node_state_error"],
            "; error costo=", validation.metrics["node_cost_error"], "; aceptada numéricamente=", validation.accepted,
            "; convergencia entre mallas=", converged)
        escribir_csv(joinpath(folder, "convergencia_mallas.csv"), ["subintervals_per_year", "intervals", "independent_controls", "status", "iterations", "mayer", "reintegrated_cost", "state_error", "cost_state_error", "control_change", "cost_change", "numerically_accepted", "mesh_converged"], mesh_rows)
        if validation.accepted && converged
            chosen = candidates[end]
            break
        end
        result.stats.status == :first_order || error("Ipopt no convergió; revisar antes de continuar")
    end
    chosen === nothing && error("No se acepta ninguna malla; consultar convergencia_mallas.csv")
    result, validation, setup = chosen.result, chosen.validation, chosen.setup
    println("Repitiendo la malla aceptada desde la misma semilla cero")
    repeated = resolver(setup, copy(setup.nlp.meta.x0), joinpath(folder, "ipopt_repeticion.log"); print_level=0)
    repeat_u = maximum(abs.(repeated.U - result.U))
    repeat_j = abs(repeated.stats.objective - result.stats.objective)
    gradient = gradiente_independiente(result.U, data)
    projected = maximum(abs.(result.U - clamp.(result.U - gradient, -1.0, 1.0)))
    checks = merge(copy(validation.checks), Dict("mesh_convergence" => true,
        "optimizer_reproducibility" => repeated.stats.status == :first_order && repeat_u <= 1e-7 && repeat_j <= 1e-8,
        "continuous_projected_gradient" => projected <= 5e-6))
    policies = [(name=name, label=label, replay=value == 0 ? baseline : FIJOS.simular(fill(value, 25), data))
        for (name, value, label) in (("u_menos1", -1.0, "No new vaccination"), ("u_cero", 0.0, "Reference"), ("u_mas1", 1.0, "Double reference rate"))]
    # Revisa los costos fijos antes de exportar la comparación con la política optimizada.
    for p in policies
        abs(p.replay.final[16] - previous["policies"][p.name]["J2"]) <= 1e-10 || error("Cambió una política fija")
    end
    push!(policies, (name="optimizada", label="Optimized", replay=validation.replay))
    report = Dict("accepted" => all(values(checks)), "global_optimality_claimed" => false,
        "checks" => checks, "metrics" => validation.metrics, "independent_checks" => validation.fixed.checks,
        "independent_metrics" => validation.fixed.metrics, "initial_controls" => zeros(25),
        "initial_state" => data.raw["state_2016"], "state_2024_endogenous" => validation.replay.segmentos[8].u[end][1:8],
        "optimal_controls" => result.U, "B2" => FIJOS.B2, "fixed_results" => abspath(fixed_folder),
        "accepted_subintervals_per_year" => setup.k, "optimizer_repeat_control_error" => repeat_u,
        "optimizer_repeat_cost_error" => repeat_j, "continuous_projected_gradient" => projected,
        "discretization" => "Gauss-Legendre 3; backend manual; 25 independent annual controls",
        "tol" => 1e-10, "max_iter" => 1000, "bound_relax_factor" => 0.0,
        "intermediate_state_constraint" => false, "terminal_state_free" => true)
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    report["accepted"] || error("Falló reproducibilidad o estacionariedad; no se acepta el resultado")
    # El exportador de E1 es genérico en FIJOS.ANIOS y conserva sus columnas y precisión originales.
    guardar_tablas(folder, result, merge(validation, (gradient=gradient,)), policies, data)
    escribir_csv(joinpath(folder, "estados_2024.csv"), vcat(["policy"], string.(collect(FIJOS.Tr4F0F1.COMPARTIMENTOS))),
        [vcat([p.name], p.replay.segmentos[8].u[end][1:8]) for p in policies])
    report["figure_paths"] = generar_figuras(policies, result.U, data, stamp)
    report["preservation"] = FIJOS.verificar_preservacion()
    FIJOS.Tr4Configuracion.verificar_fuentes(data)
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    sources = vcat(FUENTES_REUTILIZADAS, [joinpath(@__DIR__, name) for name in
        ("j2_e2.jl", "validacion_e2.jl", "reutilizacion.jl", "optimizacion_e2.jl", "figuras_e2.jl", "ejecutar_fijos.jl", "ejecutar_optimizacion.jl")],
        [joinpath(RAIZ_TR4, "experimentos", "J1", "refinamiento_E2", "refinar_e2.jl"),
        joinpath(FIJOS.E1, "j2_controles_fijos.jl"), joinpath(FIJOS.E1, "validacion_fija.jl"),
        joinpath(FIJOS.E1, "optimizacion", "validacion_y_resultados.jl"), joinpath(FIJOS.E1, "optimizacion", "figuras_j2.jl")])
    escribir_toml(joinpath(folder, "fuentes.toml"), Dict("paths" => sources,
        "sha256" => [bytes2hex(sha256(read(path))) for path in sources], "julia_version" => string(VERSION),
        "OptimalControl_version" => string(pkgversion(OptimalControl)), "NLPModelsIpopt_version" => string(pkgversion(NLPModelsIpopt))))
    @testset "J2-E2: optimización y validación independiente" begin
        @test report["accepted"]
        @test !report["global_optimality_claimed"]
        @test report["preservation"]["accepted"]
        @test length(result.U) == 25
        @test length(report["figure_paths"]) == 10
        # Expone todos los criterios de aceptación y sus verificaciones independientes.
        for passed in values(checks)
            @test passed
        end
        # Mantiene los criterios epidemiológicos validados antes de optimizar.
        for passed in values(validation.fixed.checks)
            @test passed
        end
        # Comprueba que las tablas exportadas sean rectangulares y legibles.
        for (directory, _, files) in walkdir(folder), name in filter(p -> endswith(p, ".csv"), files)
            lines = readlines(joinpath(directory, name))
            n = length(split(first(lines), ','))
            @test all(row -> length(split(row, ',')) == n, lines[2:end])
        end
    end
    println("J2-E2 aceptada: ", report["accepted"], "; costo reintegrado=", validation.replay.final[16])
    println("Resultados: ", folder)
    return (folder=folder, report=report)
end
include("figuras_e2.jl")
end
