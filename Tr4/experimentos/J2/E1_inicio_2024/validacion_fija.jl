# Aísla el proveedor archivado de J1 para contrastar parámetros sin cargar optimizadores.
module J1Preservado
const RAIZ = normpath(joinpath(@__DIR__, "..", "..", "J1", "E1_inicio_2024", "codigo"))
include(joinpath(RAIZ, "f0_f1.jl"))
include(joinpath(RAIZ, "configuracion_control.jl"))
end

# Comprueba el contenido y el inventario de los originales frente a la captura anterior a J2.
function verificar_preservacion()
    baseline = TOML.parsefile(joinpath(@__DIR__, "preservacion_inicial.toml"))
    changed = String[]
    # Verifica cada archivo original, incluidos el modelo, E1/E2 y las fuentes F1.
    for (path, expected) in zip(baseline["paths"], baseline["sha256"])
        if !isfile(path) || bytes2hex(sha256(read(path))) != expected
            push!(changed, path)
        end
    end
    observed = Set{String}()
    separator = Sys.iswindows() ? "\\" : "/"
    excluded = normpath(joinpath(@__DIR__, ".."))
    audit_root = normpath(joinpath(RAIZ_TR4, "organizacion"))
    # Detecta también archivos añadidos fuera de la nueva carpeta J2.
    for root in baseline["protected_roots"]
        # Recorre las carpetas protegidas sin escribir ni ejecutar sus archivos.
        for (folder, _, files) in walkdir(root)
            # La copia de auditoría no forma parte de las fuentes científicas.
            audit_relative = relpath(folder, audit_root)
            (audit_relative == "." || first(splitpath(audit_relative)) != "..") && continue
            relative = relpath(folder, excluded)
            (relative == "." || !(first(splitpath(relative)) == "..")) && continue
            # Construye el inventario actual para compararlo con el conjunto original.
            for name in files
                push!(observed, normpath(joinpath(folder, name)))
            end
        end
    end
    original_roots = Set(path for path in baseline["paths"] if any(root ->
        startswith(normpath(path), normpath(root) * separator),
        baseline["protected_roots"]))
    added = sort!(collect(setdiff(observed, original_roots)))
    removed = sort!(collect(setdiff(original_roots, observed)))
    return Dict("accepted" => isempty(changed) && isempty(added) && isempty(removed),
                "checked_files" => length(baseline["paths"]), "changed_or_missing" => changed,
                "added_outside_J2" => added, "removed" => removed)
end

# Recupera los datos del proveedor archivado con su propia instantánea preservada.
function cargar_j1_preservado()
    config = J1Preservado.Tr4Configuracion.ConfiguracionControl()
    return J1Preservado.Tr4Configuracion.cargar_datos(config)
end

# Calcula los flujos y el costo de manera independiente a flujos_j2 y a los contadores.
function integrando_independiente(t, x, u, year, data_j1)
    p = J1Preservado.Tr4Configuracion.tasas_control(t, data_j1; annual_year=year)
    row = data_j1.demographic[year - 2016 + 1]
    weight = row["P15_19_f"] / row["P15_49_f"]
    rate = -(1 + u) * log(1 - weight)
    sf, vf, inf, lsil, hsil, cc, sm, im = x
    lf = p.beta_f * im / max(sm + im, eps(Float64))
    lm = p.beta_m * (inf + lsil + hsil) / max(sf + vf + inf + lsil + hsil + cc, eps(Float64))
    flows = [lf * (sf + (1 - p.eV) * vf), lm * sm, p.PL * inf, p.PH * lsil, p.PrC * hsil]
    vaccination = rate * sf
    penalty = 3 * u^2
    cost = 10 * flows[1] + 10 * flows[2] + 3 * flows[3] + 3 * flows[4] + flows[5] + penalty
    loss_v = (lf * (1 - p.eV) + p.J_df) * vf
    # Los últimos ocho términos permiten verificar los balances integrales de todos los estados.
    parameters = J1Preservado.Tr4F0F1.ParametrosTr4(p;
        modo_demografico=:constant_population_differentiated)
    dx = J1Preservado.Tr4F0F1.tr4_rhs_controlado(t, x, parameters, rate)
    return vcat(flows, vaccination, penalty, cost, loss_v, dx)
end

# Integra únicamente los ocho estados con Tsit5 y el proveedor archivado de J1.
function simular_independiente(U, data_j1)
    state = copy(data_j1.raw["state_2024"])
    segments = Any[]
    # Conserva el extremo izquierdo del proveedor anual y el estado final del año anterior.
    for (i, year) in enumerate(ANIOS)
        row = data_j1.demographic[year - 2016 + 1]
        rate = -(1 + U[i]) * log(1 - row["P15_19_f"] / row["P15_49_f"])
        parameters = J1Preservado.Tr4Configuracion.parametros_control(data_j1; annual_year=year)
        rhs = (x, _, t) -> J1Preservado.Tr4F0F1.tr4_rhs_controlado(t, x, parameters, rate)
        problem = ODEProblem(rhs, copy(state), (Float64(year - 2016), Float64(year - 2015)))
        sol = solve(problem, Tsit5(); OPCIONES..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló Tsit5 en $year")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=copy(U), segmentos=segments, final=state)
end

# Integra por Simpson compuesto los flujos de una trayectoria; no usa sus contadores.
function cuadratura_independiente(replay, data_j1; n=800)
    n > 0 && iseven(n) || throw(ArgumentError("Simpson exige n positivo y par"))
    annual = zeros(length(ANIOS), 17)
    # Separa cada año para no mezclar tasas ni proveedores en las discontinuidades.
    for (i, year) in enumerate(ANIOS)
        # Incluye ambos extremos con el proveedor del año que se está integrando.
        for j in 0:n
            t = Float64(year - 2016) + j / n
            weight = j == 0 || j == n ? 1 : isodd(j) ? 4 : 2
            values = integrando_independiente(t, replay.segmentos[i](t)[1:8], replay.U[i], year, data_j1)
            annual[i, :] .+= (weight / (3n)) .* values
        end
    end
    return annual
end

# Contrasta el proveedor reutilizado con el archivado y con las tablas de interpolación.
function comprobar_proveedores(data, data_j1)
    error_archived, error_table = 0.0, 0.0
    # Comprueba extremos e interiores de los diecisiete años, incluido el cierre constante de 2040.
    for year in ANIOS, fraction in (0.0, 0.211, 0.5, 1.0)
        t = year - 2016 + fraction
        current = tasas_control(t, data; annual_year=year)
        archived = J1Preservado.Tr4Configuracion.tasas_control(t, data_j1; annual_year=year)
        # Compara todos los parámetros físicos; k_f del proveedor se ignora en F0.
        for name in keys(current)
            error_archived = max(error_archived, abs(getproperty(current, name) - getproperty(archived, name)))
        end
        i = year - 2016 + 1
        a, b = data.demographic[i], data.demographic[min(i + 1, length(data.demographic))]
        # Verifica la interpolación demográfica directamente desde los nodos preservados.
        for key in ("J_df", "J_dm", "J_d")
            expected = a[key] + fraction * (b[key] - a[key])
            error_table = max(error_table, abs(getproperty(current, Symbol(key)) - expected))
        end
    end
    return Dict("archived_provider_max_error" => error_archived,
                "demography_interpolation_max_error" => error_table,
                "initial_state_matches_archive" => data.raw["state_2024"] == data_j1.raw["state_2024"],
                "accepted" => error_archived == 0 && error_table <= 1e-15 &&
                    data.raw["state_2024"] == data_j1.raw["state_2024"])
end

# Valida una política con repetición determinista, otra integración y balances independientes.
function validar_politica(replay, repeat_run, independent, data, data_j1)
    annual = cuadratura_independiente(independent, data_j1; n=800)
    coarse = cuadratura_independiente(independent, data_j1; n=400)
    same_trajectory = cuadratura_independiente(replay, data_j1; n=800)
    metrics = Dict("population_f_error" => 0.0, "population_m_error" => 0.0,
        "minimum_state" => Inf, "minimum_flow" => Inf, "reproducibility_error" => 0.0,
        "independent_state_error" => 0.0, "flow_formula_error" => 0.0,
        "vaccination_direction_error" => 0.0, "population_derivative_error" => 0.0,
        "counter_monotonicity_violation" => 0.0, "continuity_error" => 0.0,
        "annual_balance_error" => 0.0, "vaccinated_balance_error" => 0.0,
        "annual_counter_quadrature_error" => 0.0)
    continuity = Vector{Vector{Float64}}()
    # Revisa también el interior de los intervalos; no se limita a los cierres anuales.
    for (i, year) in enumerate(ANIOS)
        sol = replay.segmentos[i]
        par = parametros_control(data; annual_year=year)
        previous_counter = sol.u[1][14]
        # Usa una malla de diagnóstico de 800 subdivisiones sin recortar estados negativos.
        for j in 0:800
            t = Float64(year - 2016) + j / 800
            z = sol(t)
            x = z[1:8]
            f = flujos_j2(t, x, replay.U[i], year, data)
            oracle = integrando_independiente(t, x, replay.U[i], year, data_j1)
            dx0 = F0(t, x, par)
            dx = tr4_rhs_controlado(t, x, par, tasa_aplicada(year, replay.U[i], data))
            metrics["population_f_error"] = max(metrics["population_f_error"], abs(sum(x[1:6]) - 1))
            metrics["population_m_error"] = max(metrics["population_m_error"], abs(sum(x[7:8]) - 1))
            metrics["minimum_state"] = min(metrics["minimum_state"], minimum(x))
            metrics["minimum_flow"] = min(metrics["minimum_flow"], minimum(oracle[1:6]))
            metrics["reproducibility_error"] = max(metrics["reproducibility_error"], maximum(abs.(z - repeat_run.segmentos[i](t))))
            metrics["independent_state_error"] = max(metrics["independent_state_error"], maximum(abs.(x - independent.segmentos[i](t))))
            metrics["flow_formula_error"] = max(metrics["flow_formula_error"], maximum(abs.(vcat(f.epidemiologicos, f.vacunacion) - oracle[1:6])))
            expected_direction = vcat(-f.vacunacion, f.vacunacion, zeros(6))
            metrics["vaccination_direction_error"] = max(metrics["vaccination_direction_error"], maximum(abs.(dx - dx0 - expected_direction)))
            metrics["population_derivative_error"] = max(metrics["population_derivative_error"], abs(sum(dx[1:6])), abs(sum(dx[7:8])))
            metrics["counter_monotonicity_violation"] = max(metrics["counter_monotonicity_violation"], previous_counter - z[14])
            previous_counter = z[14]
        end
        delta = sol.u[end] - sol.u[1]
        metrics["annual_balance_error"] = max(metrics["annual_balance_error"], maximum(abs.(delta[1:8] - annual[i, 10:17])))
        metrics["vaccinated_balance_error"] = max(metrics["vaccinated_balance_error"], abs(delta[14] - delta[2] - annual[i, 9]))
        metrics["annual_counter_quadrature_error"] = max(metrics["annual_counter_quadrature_error"], maximum(abs.(delta[9:16] - annual[i, 1:8])))
        if i < length(ANIOS)
            jump = maximum(abs.(sol.u[end] - replay.segmentos[i + 1].u[1]))
            metrics["continuity_error"] = max(metrics["continuity_error"], jump)
            push!(continuity, [Float64(year + 1), jump])
        end
    end
    totals = vec(sum(annual; dims=1))
    metrics["quadrature_refinement_error"] = maximum(abs.(vec(sum(coarse; dims=1)) - totals))
    metrics["counter_quadrature_error"] = maximum(abs.(replay.final[9:16] - totals[1:8]))
    metrics["same_trajectory_quadrature_error"] = maximum(abs.(replay.final[9:16] - vec(sum(same_trajectory[:, 1:8]; dims=1))))
    metrics["cost_independent_error"] = abs(replay.final[16] - totals[8])
    metrics["cost_components_error"] = abs(replay.final[16] - sum(PESOS .* replay.final[9:13]) - replay.final[15])
    metrics["penalty_exact_error"] = abs(replay.final[15] - 3sum(abs2, replay.U))
    # Evalúa por separado los criterios y conserva sus errores para inspección posterior.
    checks = Dict(
        "initial_F1_2024" => replay.segmentos[1].u[1][1:8] == data.raw["state_2024"],
        "initial_counters_zero" => all(iszero, replay.segmentos[1].u[1][9:16]),
        "annual_controls" => length(replay.U) == 17 && all(u -> -1 <= u <= 1, replay.U),
        "populations_conserved" => max(metrics["population_f_error"], metrics["population_m_error"]) <= 1e-9,
        "states_nonnegative" => metrics["minimum_state"] >= -1e-10,
        "flows_nonnegative" => metrics["minimum_flow"] >= -1e-12,
        "reproducibility" => metrics["reproducibility_error"] <= 1e-12,
        "independent_integration" => metrics["independent_state_error"] <= 1e-8,
        "flow_definitions" => metrics["flow_formula_error"] <= 1e-13,
        "single_population_weight" => metrics["vaccination_direction_error"] <= 1e-13,
        "differentiated_demography" => metrics["population_derivative_error"] <= 1e-13,
        "counter_monotone" => metrics["counter_monotonicity_violation"] <= 1e-12,
        "annual_continuity" => metrics["continuity_error"] == 0,
        "state_integral_balances" => metrics["annual_balance_error"] <= 1e-8,
        "vaccinated_integral_balance" => metrics["vaccinated_balance_error"] <= 1e-8,
        "annual_counters" => metrics["annual_counter_quadrature_error"] <= 1e-7,
        "quadrature_convergence" => metrics["quadrature_refinement_error"] <= 1e-8,
        "accumulated_counters" => metrics["counter_quadrature_error"] <= 1e-7,
        "independent_cost" => metrics["cost_independent_error"] <= 1e-7,
        "quadrature_on_primary" => metrics["same_trajectory_quadrature_error"] <= 1e-7,
        "cost_sum" => metrics["cost_components_error"] <= 1e-10,
        "exact_penalty" => metrics["penalty_exact_error"] <= 1e-10,
        "zero_new_vaccinations_when_u_minus1" => !all(==(-1), replay.U) || replay.final[14] == 0)
    return (accepted=all(values(checks)), checks=checks, metrics=metrics,
            annual=annual, totals=totals, continuity=continuity)
end

# Escribe tablas nuevas y conserva la precisión Float64 de los diagnósticos.
function escribir_csv(path, header, rows)
    open(path, "w") do io
        println(io, join(header, ','))
        # Cada fila procede de esta ejecución; nunca se abre una salida histórica para escritura.
        for row in rows
            println(io, join(string.(row), ','))
        end
    end
end

# Guarda TOML únicamente dentro de la carpeta nueva de resultados de J2-E1.
function escribir_toml(path, data)
    open(path, "w") do io
        TOML.print(io, data; sorted=true)
    end
end

# Exporta resultados comparables, contadores acumulados y series con ambos extremos anuales.
function guardar_resultados(folder, cases, data, provider, preservation)
    rate_rows = []
    # Documenta las tres tasas permitidas y la cobertura nominal equivalente sin limitarla.
    for year in ANIOS
        ref = referencia_anual(year, data)
        push!(rate_rows, [year, ref.c_nominal, ref.w, ref.c_ponderada, ref.k_ref,
                         0.0, ref.k_ref, 2ref.k_ref, 2 - ref.w])
    end
    escribir_csv(joinpath(folder, "tasas_anuales.csv"),
        ["year", "c_nominal", "w", "c_ponderada", "k_ref_year_minus1", "k_u_minus1", "k_u_zero", "k_u_plus1", "c_equiv_u_plus1"], rate_rows)
    summary_rows, cost_rows, flow_rows, final_rows, continuity_rows = [], [], [], [], []
    report = Dict{String,Any}("provider" => provider, "preservation" => preservation,
                             "optimizer_used" => false, "policies" => Dict{String,Any}())
    # Separa las tres políticas fijas sin seleccionar una política óptima.
    for case in cases
        name, replay, validation = case.name, case.replay, case.validation
        weighted = collect(PESOS) .* replay.final[9:13]
        push!(summary_rows, [name, replay.U[1], replay.final[16], validation.totals[8], replay.final[14],
                             validation.metrics["population_f_error"], validation.metrics["population_m_error"], validation.metrics["minimum_state"]])
        push!(cost_rows, vcat([name], weighted, replay.final[15], replay.final[16], validation.totals[8]))
        push!(flow_rows, vcat([name], replay.final[9:14]))
        push!(final_rows, vcat([name], replay.final[1:8]))
        # Conserva los errores de continuidad en las dieciséis fronteras interiores.
        for row in validation.continuity
            push!(continuity_rows, vcat([name], row))
        end
        policy_folder = joinpath(folder, name)
        mkdir(policy_folder)
        annual_rows, trajectory_rows = [], []
        # Exporta los incrementos anuales y una serie de 200 subdivisiones por año.
        for (i, year) in enumerate(ANIOS)
            sol = replay.segmentos[i]
            delta = sol.u[end] - sol.u[1]
            push!(annual_rows, vcat([year, replay.U[i], tasa_aplicada(year, replay.U[i], data)], delta[9:16], validation.annual[i, 1:8]))
            # Los tiempos repetidos en una frontera permiten inspeccionar sus dos lados.
            for j in 0:200
                t = Float64(year - 2016) + j / 200
                z = sol(t)
                f = flujos_j2(t, z[1:8], replay.U[i], year, data)
                push!(trajectory_rows, vcat([t, 2016 + t, year, replay.U[i], tasa_aplicada(year, replay.U[i], data)],
                                           z, f.epidemiologicos, f.vacunacion))
            end
        end
        counters = ["Q_HPV_f", "Q_HPV_m", "Q_LSIL", "Q_HSIL", "Q_CC", "Q_vac", "penalty", "J2"]
        escribir_csv(joinpath(policy_folder, "anual.csv"), vcat(["year", "u_f", "k_f_year_minus1"], counters, "ind_" .* counters), annual_rows)
        escribir_csv(joinpath(policy_folder, "trayectoria.csv"),
            vcat(["t", "calendar", "provider_year", "u_f", "k_f_year_minus1"], collect(string.(COMPARTIMENTOS)), counters,
                 ["q_If", "q_Im", "q_L", "q_H", "q_C", "q_vac"]), trajectory_rows)
        report["policies"][name] = Dict("accepted" => validation.accepted, "u_f" => replay.U[1],
            "checks" => validation.checks, "metrics" => validation.metrics,
            "J2" => replay.final[16], "vaccinations_normalized" => replay.final[14],
            "unweighted_epidemiological_events" => replay.final[9:13],
            "weighted_epidemiological_costs" => weighted, "penalty" => replay.final[15])
    end
    escribir_csv(joinpath(folder, "resumen_politicas.csv"), ["policy", "u_f", "J2", "J2_independent", "vaccinations_normalized", "Nf_max_error", "Nm_max_error", "minimum_state"], summary_rows)
    escribir_csv(joinpath(folder, "contribuciones_costo.csv"), ["policy", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "penalty", "J2", "J2_independent"], cost_rows)
    escribir_csv(joinpath(folder, "flujos_acumulados.csv"), ["policy", "HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "vaccination"], flow_rows)
    escribir_csv(joinpath(folder, "estados_finales.csv"), vcat(["policy"], collect(string.(COMPARTIMENTOS))), final_rows)
    escribir_csv(joinpath(folder, "continuidad_anual.csv"), ["policy", "calendar_boundary", "max_state_and_counter_jump"], continuity_rows)
    report["accepted"] = provider["accepted"] && preservation["accepted"] && all(case.validation.accepted for case in cases)
    escribir_toml(joinpath(folder, "validacion.toml"), report)
    escribir_toml(joinpath(folder, "configuracion.toml"), Dict(
        "experiment" => "J2_E1_inicio_2024", "t0" => 8.0, "tf" => 25.0, "years" => collect(ANIOS),
        "B2" => B2, "weights" => collect(PESOS), "c_ref" => 1.0, "T_v" => 1.0,
        "relative_bounds" => [-1.0, 1.0], "nominal_equivalent_cap" => false,
        "epidemiological_states" => 8, "diagnostic_accumulators" => 8,
        "initial_state" => data.raw["state_2024"], "frozen_F1" => data.raw["frozen"],
        "conditioning_F1" => data.raw["conditioning"], "theta_F1" => data.raw["theta"],
        "source_configuration" => data.raw["source_configuration"], "source_history" => data.raw["source_history"],
        "demography" => "constant_population_differentiated", "julia_version" => string(VERSION),
        "OrdinaryDiffEq_version" => string(Base.pkgversion(OrdinaryDiffEq)),
        "primary_method" => "Vern9: ocho estados y contadores diagnósticos",
        "independent_method" => "Tsit5: ocho estados; Simpson compuesto con 400 y 800 subdivisiones por año",
        "reltol" => OPCIONES.reltol, "abstol" => OPCIONES.abstol, "dtmax" => OPCIONES.dtmax,
        "optimizer_used" => false, "figures_generated" => false))
    source_paths = [joinpath(@__DIR__, name) for name in
        ("j2_controles_fijos.jl", "validacion_fija.jl", "ejecutar_validacion.jl", "ejecutar_pruebas.ps1", "preservacion_inicial.toml")]
    escribir_toml(joinpath(folder, "fuentes_j2.toml"), Dict(
        "paths" => source_paths, "sha256" => [bytes2hex(sha256(read(path))) for path in source_paths]))
    inventory_path = joinpath(folder, "archivos_creados.csv")
    paths = String[]
    # Registra las rutas completas de los archivos nuevos para facilitar su revisión.
    for (root, _, files) in walkdir(@__DIR__)
        # Incluye todas las ejecuciones de J2-E1 y conserva sus carpetas independientes.
        for name in files
            push!(paths, joinpath(root, name))
        end
    end
    push!(paths, inventory_path)
    escribir_csv(inventory_path, ["absolute_path"], [[path] for path in sort!(unique(paths))])
    return report
end

# Ejecuta exclusivamente las tres simulaciones fijas y su validación reproducible.
function ejecutar_validacion()
    before = verificar_preservacion()
    before["accepted"] || error("Falló la preservación antes de ejecutar: $before")
    data, data_j1 = cargar_f1(), cargar_j1_preservado()
    provider = comprobar_proveedores(data, data_j1)
    cases = []
    # Cada política utiliza un vector de diecisiete valores, sin búsqueda ni optimización.
    for (name, value) in (("u_menos1", -1.0), ("u_cero", 0.0), ("u_mas1", 1.0))
        println("Simulando política fija: ", name)
        controls = fill(value, length(ANIOS))
        replay = simular(controls, data)
        repeated = simular(controls, data)
        independent = simular_independiente(controls, data_j1)
        validation = validar_politica(replay, repeated, independent, data, data_j1)
        push!(cases, (name=name, replay=replay, validation=validation))
        println(name, ": J2=", replay.final[16], "; vacunaciones=", replay.final[14],
                "; accepted=", validation.accepted)
    end
    preservation = verificar_preservacion()
    root = joinpath(@__DIR__, "resultados")
    mkpath(root)
    stamp = Dates.format(now(UTC), dateformat"yyyymmddTHHMMSSsss")
    folder = joinpath(root, "run_" * stamp * "Z")
    ispath(folder) && error("La salida ya existe; no se sobrescribe")
    mkdir(folder)
    report = guardar_resultados(folder, cases, data, provider, preservation)
    println("Resultados: ", folder)
    return (carpeta=folder, informe=report, casos=cases, datos=data)
end
