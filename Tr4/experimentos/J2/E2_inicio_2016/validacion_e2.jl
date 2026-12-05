# Reutiliza las cuadraturas y los balances originales sin cambiar sus tolerancias científicas.
const F0, tr4_rhs_controlado = CORE.F0, CORE.tr4_rhs_controlado
reutilizar_funciones(@__MODULE__, joinpath(E1, "validacion_fija.jl"),
    (:cuadratura_independiente, :validar_politica))

# Carga el proveedor archivado independiente y las coberturas nominales de la misma fuente F1.
function cargar_oraculo(data)
    return (archivado=CORE.cargar_j1_preservado(), nominal=data.coberturas,
        initial=copy(data.raw["state_2016"]))
end

# Convierte cobertura nominal a tasa mediante log, independientemente de log1p del camino principal.
function tasa_independiente(year, u, oracle)
    row = oracle.archivado.demographic[year - 2015]
    c = year < 2024 ? oracle.nominal[year]["coverage_f"] : 1.0
    return -(1 + u) * log(1 - c * row["P15_19_f"] / row["P15_49_f"])
end

# Evalúa flujos, costo y balances con el campo archivado; no utiliza los contadores principales.
function integrando_independiente(t, x, u, year, oracle)
    J = CORE.J1Preservado
    p = J.Tr4Configuracion.tasas_control(t, oracle.archivado; annual_year=year)
    rate = tasa_independiente(year, u, oracle)
    sf, vf, inf, lsil, hsil, cc, sm, im = x
    lf = p.beta_f * im / max(sm + im, eps(Float64))
    lm = p.beta_m * (inf + lsil + hsil) / max(sf + vf + inf + lsil + hsil + cc, eps(Float64))
    flows = [lf * (sf + (1 - p.eV) * vf), lm * sm, p.PL * inf, p.PH * lsil, p.PrC * hsil]
    vaccination, penalty = rate * sf, 3u^2
    cost = 10flows[1] + 10flows[2] + 3flows[3] + 3flows[4] + flows[5] + penalty
    loss_v = (lf * (1 - p.eV) + p.J_df) * vf
    parameters = J.Tr4F0F1.ParametrosTr4(p; modo_demografico=:constant_population_differentiated)
    dx = J.Tr4F0F1.tr4_rhs_controlado(t, x, parameters, rate)
    return vcat(flows, vaccination, penalty, cost, loss_v, dx)
end

# Reintegra únicamente los ocho estados con Tsit5 y parámetros del archivo preservado de J1.
function simular_independiente(U, oracle)
    state, segments = copy(oracle.initial), Any[]
    J = CORE.J1Preservado
    # Cierra cada intervalo con su proveedor izquierdo, también en 2021, 2023 y 2040.
    for (i, year) in enumerate(ANIOS)
        rate = tasa_independiente(year, U[i], oracle)
        p = J.Tr4Configuracion.parametros_control(oracle.archivado; annual_year=year)
        rhs = (x, _, t) -> J.Tr4F0F1.tr4_rhs_controlado(t, x, p, rate)
        sol = solve(ODEProblem(rhs, copy(state), (Float64(i - 1), Float64(i))), Tsit5();
            OPCIONES..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló Tsit5 en $year")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=copy(U), segmentos=segments, final=state)
end

# Adapta exclusivamente las dos comprobaciones de horizonte del validador original de E1.
function validar_e2(replay, repeated, independent, data, oracle)
    result = validar_politica(replay, repeated, independent, data, oracle)
    checks = copy(result.checks)
    delete!(checks, "initial_F1_2024")
    checks["initial_F1_2016"] = replay.inicial == data.raw["state_2016"]
    checks["annual_controls"] = length(replay.U) == 25 && all(u -> -1 <= u <= 1, replay.U)
    return merge(result, (accepted=all(values(checks)), checks=checks))
end

# Contrasta parámetros, tasas históricas y trayectoria F1 sin imponer x(8) como condición.
function comprobar_previa(data, oracle, reference)
    provider_error, rate_error, future_error = 0.0, 0.0, 0.0
    J = CORE.J1Preservado
    # Revisa interiores y cierres de todos los intervalos con su convención temporal original.
    for year in ANIOS, fraction in (0.0, 0.211, 0.5, 1.0)
        t = year - 2016 + fraction
        a = tasas_control(t, data; annual_year=year)
        b = J.Tr4Configuracion.tasas_control(t, oracle.archivado; annual_year=year)
        # Incluye todos los parámetros físicos y las tasas históricas archivadas.
        for key in keys(a)
            provider_error = max(provider_error, abs(getproperty(a, key) - getproperty(b, key)))
        end
    end
    # Verifica las ocho conversiones históricas y las diecisiete referencias futuras ya aceptadas.
    for year in ANIOS
        ref = referencia_anual(year, data)
        isfinite(ref.k_ref) && ref.k_ref >= 0 || error("Referencia no finita")
        if year < 2024
            rate_error = max(rate_error, abs(ref.k_ref - data.coberturas[year]["k_f"]))
        else
            future_error = max(future_error, abs(ref.k_ref - CORE.referencia_anual(year, data.base).k_ref))
        end
    end
    history_error = 0.0
    # Usa todas las filas originales de F1, sin interpolar su CSV ni sustituir el estado de 2024.
    for (i, t) in enumerate(data.history.t)
        segment = min(floor(Int, t) + 1, 8)
        history_error = max(history_error, maximum(abs.(reference.segmentos[segment](t)[1:8] - data.history.x[i, :])))
    end
    error_2024 = maximum(abs.(reference.segmentos[8].u[end][1:8] - data.raw["state_2024"]))
    checks = Dict("provider_matches_archive" => provider_error == 0,
        "historical_weighted_coverage" => rate_error <= 1e-15,
        "future_reference_matches_E1" => future_error == 0,
        "historical_trajectory_F1" => history_error <= 1e-8,
        "reference_state_2024" => error_2024 <= 1e-8,
        "initial_F1_2016" => reference.inicial == data.history.x[1, :] == data.raw["state_2016"],
        "historical_2017_unclipped" => referencia_anual(2017, data).c_nominal == 0.9921)
    return Dict("accepted" => all(values(checks)), "checks" => checks,
        "provider_error" => provider_error, "historical_rate_error" => rate_error,
        "future_reference_error" => future_error, "historical_trajectory_error" => history_error,
        "reference_state_2024_error" => error_2024, "historical_tolerance" => 1e-8,
        "intermediate_state_constraint" => false)
end

# Guarda trayectorias y eventos anuales sin alterar resultados de otros experimentos.
function guardar_politicas(folder, policies, data)
    comparisons, contributions, annual, states2024 = [], [], [], []
    base = only(filter(p -> p.name == "u_cero", policies)).replay.final
    reductions = []
    # Cada política conserva sus contadores propios iniciados en cero en 2016.
    for p in policies
        y = p.replay.final
        weighted = collect(PESOS) .* y[9:13]
        push!(comparisons, vcat([p.name, y[16], sum(weighted), y[15], y[14]], y[9:13]))
        push!(contributions, vcat([p.name], weighted, y[15:16]))
        push!(states2024, vcat([p.name], p.replay.segmentos[8].u[end][1:8]))
        delta = base[9:14] - y[9:14]
        push!(reductions, vcat([p.name], delta, 100 .* delta ./ base[9:14]))
        directory = joinpath(folder, p.name)
        mkdir(directory)
        rows = []
        # Incluye ambos lados de cada frontera para inspeccionar continuidad y cambios de flujo.
        for (i, year) in enumerate(ANIOS)
            sol = p.replay.segmentos[i]
            change = sol.u[end] - sol.u[1]
            push!(annual, vcat([p.name, year, change[14], sol.u[end][14]], change[9:13], change[15:16]))
            # Muestrea doscientas subdivisiones por año sin modificar la integración adaptativa.
            for j in 0:200
                t = i - 1 + j / 200
                z = sol(t)
                f = flujos_j2(t, z[1:8], p.replay.U[i], year, data)
                push!(rows, vcat([t, 2016 + t, year, p.replay.U[i], tasa_aplicada(year, p.replay.U[i], data)],
                    z, f.epidemiologicos, f.vacunacion))
            end
        end
        escribir_csv(joinpath(directory, "trayectoria.csv"), vcat(["t", "calendar", "provider_year", "u_f", "k_f_per_year"],
            string.(collect(Tr4F0F1.COMPARTIMENTOS)), ["Q_HPV_f", "Q_HPV_m", "Q_LSIL", "Q_HSIL", "Q_CC", "Q_vac", "penalty", "J2"],
            ["q_If", "q_Im", "q_L", "q_H", "q_C", "q_vac"]), rows)
    end
    escribir_csv(joinpath(folder, "comparacion_politicas.csv"), ["policy", "J2", "epidemiological_cost", "control_penalty", "vaccinations", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC"], comparisons)
    escribir_csv(joinpath(folder, "contribuciones_costo.csv"), ["policy", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J2"], contributions)
    escribir_csv(joinpath(folder, "vacunaciones_y_eventos_anuales.csv"), ["policy", "year", "vaccinations_annual", "vaccinations_cumulative", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "control_penalty", "J2_annual"], annual)
    escribir_csv(joinpath(folder, "estados_2024.csv"), vcat(["policy"], string.(collect(Tr4F0F1.COMPARTIMENTOS))), states2024)
    names = ["HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "vaccinations"]
    escribir_csv(joinpath(folder, "reducciones_vs_referencia.csv"), vcat(["policy"], "reduction_" .* names, "reduction_percent_" .* names), reductions)
end

# Ejecuta y valida las tres políticas antes de cargar cualquier motor de optimización.
function ejecutar_fijos()
    verificar_preservacion()["accepted"] || error("Falló la preservación inicial")
    data = cargar_f1()
    oracle = cargar_oraculo(data)
    policies, reports = [], Dict{String,Any}()
    # Nunca busca un control: aplica veinticinco copias de cada valor fijo.
    for (name, value, label) in (("u_menos1", -1.0, "No new vaccination"),
        ("u_cero", 0.0, "Reference"), ("u_mas1", 1.0, "Double reference rate"))
        println("Validando E2: ", name)
        U = fill(value, 25)
        replay = simular(U, data)
        validation = validar_e2(replay, simular(U, data), simular_independiente(U, oracle), data, oracle)
        reports[name] = Dict("accepted" => validation.accepted, "checks" => validation.checks,
            "metrics" => validation.metrics, "J2" => replay.final[16], "vaccinations" => replay.final[14])
        push!(policies, (name=name, label=label, replay=replay))
        println(name, ": J2=", replay.final[16], "; aceptada=", validation.accepted)
    end
    reference = policies[2].replay
    provider = comprobar_previa(data, oracle, reference)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss") * "Z"
    folder = joinpath(@__DIR__, "controles_fijos", "run_" * stamp)
    ispath(folder) && error("No se sobrescriben resultados")
    mkpath(folder)
    guardar_politicas(folder, policies, data)
    rates = [begin
        r = referencia_anual(year, data)
        [year, r.c_nominal, r.w, r.c_ponderada, r.k_ref, 0.0, r.k_ref, 2r.k_ref]
    end for year in ANIOS]
    escribir_csv(joinpath(folder, "tasas_referencia.csv"), ["year", "nominal_coverage", "w", "weighted_coverage", "k_ref", "k_minus1", "k_zero", "k_plus1"], rates)
    report = Dict("accepted" => provider["accepted"] && all(r["accepted"] for r in values(reports)),
        "optimizer_used" => false, "reference_cost" => reference.final[16], "policies" => reports,
        "F1_validation" => provider, "preservation" => verificar_preservacion(),
        "primary_method" => "Vern9", "independent_method" => "Tsit5 + Simpson 400/800 per year",
        "reltol" => OPCIONES.reltol, "abstol" => OPCIONES.abstol, "initial_state" => reference.inicial)
    report["accepted"] &= report["preservation"]["accepted"]
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    @testset "J2-E2: configuración, F1 y controles fijos" begin
        @test report["accepted"]
        @test report["preservation"]["accepted"]
        @test_throws DimensionMismatch validar_controles(zeros(24))
        @test_throws ArgumentError validar_controles(fill(NaN, 25))
        @test_throws ArgumentError validar_controles(fill(1.001, 25))
        # Las veinticinco referencias deben cumplir las tres políticas sin doble ponderación.
        for year in ANIOS
            r = referencia_anual(year, data)
            @test isfinite(r.k_ref)
            @test tasa_aplicada(year, -1, data) == 0
            @test tasa_aplicada(year, 0, data) == r.k_ref
            @test tasa_aplicada(year, 1, data) == 2r.k_ref
            @test -expm1(-r.k_ref) ≈ r.c_nominal * r.w atol=1e-15
        end
        # Expone cada criterio numérico y cada prueba de la trayectoria F1 preservada.
        for r in values(reports), passed in values(r["checks"])
            @test passed
        end
        # Mantiene separada la validación histórica de las simulaciones controladas.
        for passed in values(provider["checks"])
            @test passed
        end
        @test !("OptimalControl" in string.(nameof.(collect(values(Base.loaded_modules)))))
    end
    println("Controles fijos: ", folder)
    report["accepted"] || error("No se autoriza optimizar: falló la validación previa")
    return folder
end
