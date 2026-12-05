# Reutiliza sin cambios las opciones nativas de Ipopt autorizadas para J2.
reutilizar_funciones(@__MODULE__, joinpath(RAIZ_TR4, "configuracion_control", "J2", "discretizacion_optimizacion.jl"), (:resolver,))

# Identifica exactamente un control por año, incluso cuando se refinan los pasos de integración.
function mapa_anual_j3(docp, k)
    n = docp.dim_NLP_variables
    indices, year_at = collect(1:n), zeros(Int, n)
    # Agrupa los controles de todos los subintervalos de un mismo año.
    for i in 1:(17 * k)
        position = only(CD.get_OCP_control_at_time_step(indices, docp, i))
        year_at[position] = div(i - 1, k) + 1
    end
    map, representatives, annual = zeros(Int, n), Int[], zeros(Int, 17)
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
    length(unique(annual)) == 17 || error("Se perdieron controles anuales")
    return (map=map, representatives=representatives, annual=annual)
end

# Resuelve GL3 mediante Newton sin optimizar; permite inicializaciones factibles en el NLP completo.
function paso_gl3_j3(t, y, h, u, year, data, cfg, disc)
    rhs = (tau, state) -> dinamica_mayer_j3(tau, state, u, data, cfg; annual_year=year)
    slopes = repeat(rhs(t, y), 3)
    residual = v -> begin
        K = reshape(v, 10, 3)
        reduce(vcat, [K[:, j] - rhs(t + disc.butcher_c[j] * h,
            y + h * (K * disc.butcher_a[j, :])) for j in 1:3])
    end
    # Corrige treinta pendientes, incluyendo el contador continuo, con residual máximo 1e-13.
    for iteration in 1:20
        value = residual(slopes)
        maximum(abs.(value)) <= 1e-13 && break
        slopes -= ForwardDiff.jacobian(residual, slopes) \ value
    end
    residual_norm = maximum(abs.(residual(slopes)))
    residual_norm <= 1e-13 || error("Newton GL3 no convergió")
    K = reshape(slopes, 10, 3)
    return y + h * (K * disc.butcher_b), K, residual_norm
end

# Rellena nodos, controles y pendientes con la misma política; el contador nunca vuelve a cero entre años.
function semilla_gl3!(docp, U, data, cfg, k)
    full = copy(docp.nlp.meta.x0)
    indices = collect(1:docp.dim_NLP_variables)
    state = vcat(data.raw["state_2024"], 0.0, 0.0)
    full[collect(CD.get_OCP_state_at_time_step(indices, docp, 1))] .= state
    disc, residual = CD.disc_model(docp), 0.0
    # Conserva el año explícito en sus extremos para respetar el proveedor izquierdo.
    for i in 1:(17 * k)
        j = div(i - 1, k) + 1
        year, t, h = 2023 + j, 8.0 + (i - 1) / k, 1.0 / k
        state, K, local_error = paso_gl3_j3(t, state, h, U[j], year, data, cfg, disc)
        residual = max(residual, local_error)
        full[only(CD.get_OCP_control_at_time_step(indices, docp, i))] = U[j]
        full[collect(CD.get_OCP_state_at_time_step(indices, docp, i + 1))] .= state
        # Cada pendiente pertenece al estado completo de diez componentes del mismo subintervalo.
        for l in 1:3
            full[collect(CD.get_stagevars_at_time_step(indices, docp, i, l))] .= K[:, l]
        end
    end
    copyto!(docp.nlp.meta.x0, full)
    return residual
end

# Añade diecisiete diferencias anuales lineales y reconstruye los patrones dispersos completos.
function preparar_nlp(data, U; k=1)
    values = FIJOS.validar_controles(U)
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl()
    replay = simular(values, data)
    state_seed = t -> begin
        tau = clamp(t, 8.0, 25.0)
        j = FIJOS.Tr4Configuracion.indice_anual(tau, cfg)
        y = replay.segmentos[j](tau)
        vcat(y[1:8], y[16], y[14])
    end
    control_seed = t -> values[FIJOS.Tr4Configuracion.indice_anual(clamp(t, 8.0, 25.0), cfg)]
    docp = CD.direct_transcription(construir_problema_j3(data, cfg), :adnlp, :ipopt;
        time_grid=collect(range(8.0, 25.0; length=17k + 1)), disc_method=:gauss_legendre_3,
        adnlp_backend=:manual, init=(state=state_seed, control=control_seed))
    newton_error = semilla_gl3!(docp, values, data, cfg, k)
    reduction = mapa_anual_j3(docp, k)
    map, rep = reduction.map, reduction.representatives
    indices = collect(1:docp.dim_NLP_variables)
    starts = [collect(CD.get_OCP_state_at_time_step(indices, docp, (j - 1) * k + 1))[10] for j in 1:17]
    stops = [collect(CD.get_OCP_state_at_time_step(indices, docp, j * k + 1))[10] for j in 1:17]
    D = sparse(vcat(collect(1:17), collect(1:17)), vcat(starts, stops), vcat(-ones(17), ones(17)), 17, length(indices))
    m0, n = docp.dim_NLP_constraints, length(rep)
    f = w -> CD.DOCP_objective(w[map], docp)
    cons! = (out, w) -> begin
        full = w[map]
        base = similar(w, m0)
        CD.DOCP_constraints!(base, full, docp)
        out[1:m0] .= base
        # Las capacidades mantienen el límite físico w_y; la tolerancia no aparece en estas cotas.
        for j in 1:17
            out[m0 + j] = full[stops[j]] - full[starts[j]]
        end
        out
    end
    jac_full = vcat(CD.DOCP_Jacobian_pattern(docp), D .!= 0)
    r, c, _ = findnz(jac_full)
    J = sparse(r, map[c], ones(Int, length(r)), m0 + 17, n) .!= 0
    r, c, _ = findnz(CD.DOCP_Hessian_pattern(docp))
    H = sparse(map[r], map[c], ones(Int, length(r)), n, n) .!= 0
    lower, upper = fill(-Inf, n), fill(Inf, n)
    # Intersecta las cotas identificadas, conservando exactamente [-1,1] para los diecisiete controles.
    for j in eachindex(map)
        lower[map[j]] = max(lower[map[j]], docp.nlp.meta.lvar[j])
        upper[map[j]] = min(upper[map[j]], docp.nlp.meta.uvar[j])
    end
    capacities = [capacidad_anual(year, data) for year in ANIOS]
    x0 = copy(docp.nlp.meta.x0[rep])
    jb = AD.SparseADJacobian(n, f, m0 + 17, cons!, J)
    hb = AD.SparseReverseADHessian(n, f, m0 + 17, cons!, H)
    nlp = AD.ADNLPModel!(f, x0, lower, upper, cons!, vcat(docp.nlp.meta.lcon, fill(-Inf, 17)),
        vcat(docp.nlp.meta.ucon, capacities); minimize=true,
        gradient_backend=AD.ReverseDiffADGradient, jacobian_backend=jb, hessian_backend=hb,
        hprod_backend=AD.EmptyADbackend, jtprod_backend=AD.EmptyADbackend,
        jprod_backend=AD.EmptyADbackend, ghjvprod_backend=AD.EmptyADbackend, show_time=false)
    return (docp=docp, nlp=nlp, reduction=reduction, k=k, D=D, capacities=capacities,
        capacity_rows=m0 .+ collect(1:17), collocation_rows=m0, cons=cons!, cfg=cfg,
        newton_error=newton_error, seed=replay)
end

# Extrae la solución completa y reconstruye las etapas sin interpolar los controles anuales.
function extraer_solucion(setup, stats)
    docp = setup.docp
    full = stats.solution[setup.reduction.map]
    T = CD.get_time_grid(full, docp)
    X = reduce(vcat, [permutedims(collect(CD.get_OCP_state_at_time_step(full, docp, i))) for i in eachindex(T)])
    rows, disc = [], CD.disc_model(docp)
    # Conserva también el contador y el costo en las tres etapas internas de cada paso.
    for i in 1:(17 * setup.k), j in 1:3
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

# Contrasta derivadas direccionales y comprueba exactamente las diecisiete filas lineales de capacidad.
function comprobar_derivadas(setup)
    nlp, w = setup.nlp, copy(setup.nlp.meta.x0)
    direction = 1e-5 .* sin.(collect(1:length(w)))
    lambda = 0.01 .* cos.(collect(1:nlp.meta.ncon))
    f = v -> CD.DOCP_objective(v[setup.reduction.map], setup.docp)
    c = v -> setup.cons(similar(v, nlp.meta.ncon), v)
    ge = abs(dot(NM.grad(nlp, w), direction) - ForwardDiff.derivative(a -> f(w + a * direction), 0.0))
    je = maximum(abs.(NM.jac(nlp, w) * direction - vec(ForwardDiff.jacobian(a -> c(w + a[1] * direction), [0.0]))))
    lagrangian = a -> f(w + a * direction) + dot(lambda, c(w + a * direction))
    second = ForwardDiff.derivative(a -> ForwardDiff.derivative(lagrangian, a), 0.0)
    he = abs(dot(direction, Symmetric(NM.hess(nlp, w, lambda), :L) * direction) - second)
    P = sparse(collect(eachindex(setup.reduction.map)), setup.reduction.map, ones(length(setup.reduction.map)))
    ce = maximum(abs.(NM.jac(nlp, w)[setup.capacity_rows, :] - setup.D * P))
    linear_lambda = zeros(nlp.meta.ncon)
    linear_lambda[setup.capacity_rows] .= 0.17
    lh = maximum(abs.(NM.hess(nlp, w, linear_lambda) - NM.hess(nlp, w, zeros(length(linear_lambda)))))
    metrics = Dict("gradient_error" => ge, "jacobian_error" => je, "hessian_error" => he,
        "capacity_jacobian_error" => ce, "capacity_hessian_error" => lh)
    return Dict("accepted" => maximum(values(metrics)) <= 1e-10, "metrics" => metrics,
        "variables" => nlp.meta.nvar, "constraints" => nlp.meta.ncon,
        "annual_capacity_constraints" => 17, "independent_controls" => 17)
end
