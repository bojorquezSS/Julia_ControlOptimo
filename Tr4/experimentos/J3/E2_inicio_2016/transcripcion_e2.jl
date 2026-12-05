# Declara el mismo problema Mayer de J3 desde 2016; el estado de 2024 permanece endógeno.
function construir_problema_e2(data, cfg)
    initial = vcat(data.raw["state_2016"], 0.0, 0.0)
    rhs = (t, x, u) -> dinamica_mayer_j3(t, x, u, data, cfg;
        annual_year=2016 + BASE.Tr4Configuracion.indice_anual(t, cfg) - 1)
    return @def begin
        t ∈ [0.0, 25.0], time
        x = (Sf, Vf, If, L, H, Cf, Sm, Im, z, Qvac) ∈ R^10, state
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


# Identifica veinticinco controles anuales sin identificar estados de instantes distintos.
function mapa_anual_j3(docp, k)
    n = docp.dim_NLP_variables
    indices, year_at = collect(1:n), zeros(Int, n)
    # Agrupa los controles de todos los subintervalos de un mismo año.
    for i in 1:(25 * k)
        position = only(CD.get_OCP_control_at_time_step(indices, docp, i))
        year_at[position] = div(i - 1, k) + 1
    end
    map, representatives, annual = zeros(Int, n), Int[], zeros(Int, 25)
    # No identifica estados ni contadores de instantes diferentes.
    for j in 1:n
        year = year_at[j]
        if year == 0 || annual[year] == 0
            push!(representatives, j)
            map[j] = length(representatives)
            year > 0 && (annual[year] = map[j])
        else
            map[j] = annual[year]
        end
    end
    length(unique(annual)) == 25 || error("Se perdieron controles anuales")
    return (map=map, representatives=representatives, annual=annual)
end

# Adapta únicamente calendario y CI; reutiliza el paso GL3 canónico y conserva el contador global.
function semilla_gl3!(docp, U, data, cfg, k; guardar=true)
    full = copy(docp.nlp.meta.x0)
    indices = collect(1:docp.dim_NLP_variables)
    state = vcat(data.raw["state_2016"], 0.0, 0.0)
    full[collect(CD.get_OCP_state_at_time_step(indices, docp, 1))] .= state
    disc, residual = CD.disc_model(docp), 0.0
    # Conserva el año explícito en sus extremos para respetar el proveedor izquierdo.
    for i in 1:(25 * k)
        j = div(i - 1, k) + 1
        year, t, h = 2015 + j, 0.0 + (i - 1) / k, 1.0 / k
        state, K, local_error = paso_gl3_j3(t, state, h, U[j], year, data, cfg, disc)
        residual = max(residual, local_error)
        full[only(CD.get_OCP_control_at_time_step(indices, docp, i))] = U[j]
        full[collect(CD.get_OCP_state_at_time_step(indices, docp, i + 1))] .= state
        # Cada pendiente pertenece al estado completo de diez componentes del mismo subintervalo.
        for l in 1:3
            full[collect(CD.get_stagevars_at_time_step(indices, docp, i, l))] .= K[:, l]
        end
    end
    guardar && copyto!(docp.nlp.meta.x0, full)
    return (full=full, residual=residual)
end

# Añade veinticinco capacidades con los mismos patrones y derivadas validados en J3-E1.
function preparar_nlp(data, U; k=4)
    values = BASE.validar_controles(U)
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl(año_inicio=2016)
    replay = simular(values, data)
    state_seed = t -> begin
        tau = clamp(t, 0.0, 25.0)
        j = FIJOS.Tr4Configuracion.indice_anual(tau, cfg)
        y = replay.segmentos[j](tau)
        vcat(y[1:8], y[16], y[14])
    end
    control_seed = t -> values[FIJOS.Tr4Configuracion.indice_anual(clamp(t, 0.0, 25.0), cfg)]
    docp = CD.direct_transcription(construir_problema_e2(data, cfg), :adnlp, :ipopt;
        time_grid=collect(range(0.0, 25.0; length=25k + 1)), disc_method=:gauss_legendre_3,
        adnlp_backend=:manual, init=(state=state_seed, control=control_seed))
    newton_error = semilla_gl3!(docp, values, data, cfg, k).residual
    reduction = mapa_anual_j3(docp, k)
    map, rep = reduction.map, reduction.representatives
    indices = collect(1:docp.dim_NLP_variables)
    starts = [collect(CD.get_OCP_state_at_time_step(indices, docp, (j - 1) * k + 1))[10] for j in 1:25]
    stops = [collect(CD.get_OCP_state_at_time_step(indices, docp, j * k + 1))[10] for j in 1:25]
    D = sparse(vcat(collect(1:25), collect(1:25)), vcat(starts, stops), vcat(-ones(25), ones(25)), 25, length(indices))
    m0, n = docp.dim_NLP_constraints, length(rep)
    f = w -> CD.DOCP_objective(w[map], docp)
    cons! = (out, w) -> begin
        full = w[map]
        base = similar(w, m0)
        CD.DOCP_constraints!(base, full, docp)
        out[1:m0] .= base
        # Las capacidades mantienen el límite físico w_y; la tolerancia no aparece en estas cotas.
        for j in 1:25
            out[m0 + j] = full[stops[j]] - full[starts[j]]
        end
        out
    end
    jac_full = vcat(CD.DOCP_Jacobian_pattern(docp), D .!= 0)
    r, c, _ = findnz(jac_full)
    J = sparse(r, map[c], ones(Int, length(r)), m0 + 25, n) .!= 0
    r, c, _ = findnz(CD.DOCP_Hessian_pattern(docp))
    H = sparse(map[r], map[c], ones(Int, length(r)), n, n) .!= 0
    lower, upper = fill(-Inf, n), fill(Inf, n)
    # Intersecta las cotas identificadas, conservando exactamente [-1,1] para los veinticinco controles.
    for j in eachindex(map)
        lower[map[j]] = max(lower[map[j]], docp.nlp.meta.lvar[j])
        upper[map[j]] = min(upper[map[j]], docp.nlp.meta.uvar[j])
    end
    capacities = [capacidad_anual(year, data) for year in ANIOS]
    x0 = copy(docp.nlp.meta.x0[rep])
    jb = AD.SparseADJacobian(n, f, m0 + 25, cons!, J)
    hb = AD.SparseReverseADHessian(n, f, m0 + 25, cons!, H)
    nlp = AD.ADNLPModel!(f, x0, lower, upper, cons!, vcat(docp.nlp.meta.lcon, fill(-Inf, 25)),
        vcat(docp.nlp.meta.ucon, capacities); minimize=true,
        gradient_backend=AD.ReverseDiffADGradient, jacobian_backend=jb, hessian_backend=hb,
        hprod_backend=AD.EmptyADbackend, jtprod_backend=AD.EmptyADbackend,
        jprod_backend=AD.EmptyADbackend, ghjvprod_backend=AD.EmptyADbackend, show_time=false)
    return (docp=docp, nlp=nlp, reduction=reduction, k=k, D=D, capacities=capacities,
        capacity_rows=m0 .+ collect(1:25), collocation_rows=m0, cons=cons!, cfg=cfg,
        newton_error=newton_error, seed=replay)
end

# Reconstruye todos los nodos y etapas de los veinticinco años sin interpolar controles.
function extraer_solucion(setup, stats)
    docp = setup.docp
    full = stats.solution[setup.reduction.map]
    T = CD.get_time_grid(full, docp)
    X = reduce(vcat, [permutedims(collect(CD.get_OCP_state_at_time_step(full, docp, i))) for i in eachindex(T)])
    rows, disc = [], CD.disc_model(docp)
    # Conserva también el contador y el costo en las tres etapas internas de cada paso.
    for i in 1:(25 * setup.k), j in 1:3
        state = collect(CD.get_OCP_state_at_time_step(full, docp, i))
        h = T[i + 1] - T[i]
        # Utiliza los coeficientes exactos de la transcripción instalada.
        for l in 1:3
            state .+= h * disc.butcher_a[j, l] .* CD.get_stagevars_at_time_step(full, docp, i, l)
        end
        push!(rows, vcat(T[i] + h * disc.butcher_c[j], state))
    end
    return (U=copy(stats.solution[setup.reduction.annual]), T=T, X=X,
        stages=reduce(vcat, permutedims.(rows)), full=full, stats=stats)
end

# Reutiliza las pruebas de derivadas canónicas y adapta únicamente sus metadatos de horizonte.
function comprobar_derivadas(setup)
    report = J3E1.comprobar_derivadas(setup)
    report["annual_capacity_constraints"] = length(setup.capacity_rows)
    report["independent_controls"] = length(unique(setup.reduction.annual))
    report["accepted"] &= report["annual_capacity_constraints"] == 25 && report["independent_controls"] == 25
    return report
end
