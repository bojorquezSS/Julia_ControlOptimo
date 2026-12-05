module OptimizacionJ2E1

using OptimalControl, NLPModelsIpopt, ForwardDiff, LinearAlgebra, TOML, SHA, Dates
include(joinpath(@__DIR__, "..", "j2_controles_fijos.jl"))
const FIJOS = Tr4J2E1
const CD = OptimalControl.CTDirect
const NM = CD.NLPModels
const RAIZ_TR4 = FIJOS.RAIZ_TR4
const RAIZ_FIGURAS = joinpath(RAIZ_TR4, "figuras", "J2", "E1_inicio_2024")
const ETAPA2 = joinpath(@__DIR__, "..", "resultados", "run_20261204T030659601Z")
const UMBRAL_REFERENCIA = 6.118284656
const TOL_COSTO = 1e-7
const TOL_ESTADO = 1e-7

# Comprueba las huellas anteriores a esta etapa, incluidos los controles fijos validados.
function verificar_preservacion()
    original = TOML.parsefile(joinpath(@__DIR__, "preservacion_etapa3.toml"))
    changed = String[]
    # Comprueba todos los originales sin modificar ni regenerar sus resultados.
    for (path, expected) in zip(original["paths"], original["sha256"])
        (!isfile(path) || bytes2hex(sha256(read(path))) != expected) && push!(changed, path)
    end
    additions = String[]
    known = Set(normpath.(original["paths"]))
    # Las únicas ubicaciones nuevas permitidas son optimización J2-E1 y sus figuras.
    for (folder, _, files) in walkdir(RAIZ_TR4)
        own = any(root -> first(splitpath(relpath(folder, root))) != "..", (@__DIR__, RAIZ_FIGURAS))
        own && continue
        # Detecta archivos añadidos en J1, en la etapa 2 o en otras rutas protegidas.
        for name in files
            path = normpath(joinpath(folder, name))
            path in known || push!(additions, path)
        end
    end
    e2 = normpath(joinpath(@__DIR__, "..", "..", "E2_inicio_2016"))
    empty_e2 = isempty(readdir(e2))
    return Dict("accepted" => isempty(changed) && isempty(additions) && empty_e2,
        "checked_files" => length(original["paths"]), "changed_or_missing" => changed,
        "added_outside_authorized_paths" => additions, "J2_E2_empty" => empty_e2)
end

# Recupera el escalar de control de la interfaz de OptimalControl.
escalar(u) = u isa Number ? u : only(u)

# Evalúa el campo original y el costo J2; el control relativo no es una tasa física.
function dinamica_mayer(t, y, control, data, cfg)
    u = escalar(control)
    year = 2024 + FIJOS.Tr4Configuracion.indice_anual(t, cfg) - 1
    x = view(y, 1:8)
    k = (1 + u) * FIJOS.referencia_anual(year, data).k_ref
    p = FIJOS.Tr4Configuracion.parametros_control(data; annual_year=year)
    dx = FIJOS.Tr4F0F1.tr4_rhs_controlado(t, x, p, k)
    f = FIJOS.flujos_j2(t, x, 0.0, year, data) # Solo se reutilizan sus flujos epidemiológicos.
    return vcat(dx, sum(FIJOS.PESOS .* f.epidemiologicos) + 3u^2)
end

# Declara Mayer con ocho estados epidemiológicos y un contador de costo; el terminal queda libre.
function construir_problema(data, cfg)
    initial = vcat(data.raw["state_2024"], 0.0)
    rhs = (t, x, u) -> dinamica_mayer(t, x, u, data, cfg)
    ocp = @def begin
        t ∈ [8.0, 25.0], time
        x = (Sf, Vf, If, L, H, Cf, Sm, Im, z) ∈ R^9, state
        u ∈ R, control
        x(8.0) == initial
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
    return ocp
end

# Construye la semilla factible u=0 con la integración validada y la malla anual de J1-E1.
function preparar_nlp(data)
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl()
    seed = FIJOS.simular(zeros(17), data)
    # CTModels puede sondear t=0 al leer la semilla; solo se acota ese sondeo.
    initial_state = t -> begin
        tau = clamp(t, 8.0, 25.0)
        i = FIJOS.Tr4Configuracion.indice_anual(tau, cfg)
        y = seed.segmentos[i](tau)
        vcat(y[1:8], y[16])
    end
    initial_control = t -> 0.0
    ocp = construir_problema(data, cfg)
    docp = CD.direct_transcription(ocp, :adnlp, :ipopt; time_grid=collect(8.0:25.0),
        disc_method=:gauss_legendre_3, adnlp_backend=:manual,
        init=(state=initial_state, control=initial_control))
    positions = [only(CD.get_OCP_control_at_time_step(collect(1:docp.dim_NLP_variables), docp, i)) for i in 1:17]
    all(docp.nlp.meta.lvar[positions] .== -1) && all(docp.nlp.meta.uvar[positions] .== 1) ||
        error("La transcripción no conservó ambas cotas del control")
    all(iszero, docp.nlp.meta.x0[positions]) || error("La semilla debe ser u_f=0")
    return (docp=docp, seed=seed, cfg=cfg)
end

# Contrasta gradiente, jacobiano y hessiano dispersos con derivadas direccionales independientes.
function comprobar_derivadas(docp)
    nlp = docp.nlp
    w = copy(nlp.meta.x0)
    direction = 1e-5 .* sin.(collect(1:length(w)))
    lambda = 0.01 .* cos.(collect(1:docp.dim_NLP_constraints))
    f = v -> CD.DOCP_objective(v, docp)
    constraints = v -> begin
        out = similar(v, docp.dim_NLP_constraints)
        CD.DOCP_constraints!(out, v, docp)
        out
    end
    gradient_error = abs(dot(NM.grad(nlp, w), direction) - ForwardDiff.derivative(a -> f(w + a * direction), 0.0))
    jacobian_error = maximum(abs.(NM.jac(nlp, w) * direction - vec(ForwardDiff.jacobian(a -> constraints(w + a[1] * direction), [0.0]))))
    lagrangian = a -> f(w + a * direction) + dot(lambda, constraints(w + a * direction))
    second = ForwardDiff.derivative(a -> ForwardDiff.derivative(lagrangian, a), 0.0)
    hessian_error = abs(dot(direction, Symmetric(NM.hess(nlp, w, lambda), :L) * direction) - second)
    return Dict("gradient_error" => gradient_error, "jacobian_error" => jacobian_error,
        "hessian_error" => hessian_error,
        "accepted" => maximum((gradient_error, jacobian_error, hessian_error)) < 1e-10)
end

# Extrae estados, controles y etapas reales del NLP, sin interpolar el control entre años.
function extraer_solucion(docp, stats)
    full = copy(stats.solution)
    T = CD.get_time_grid(full, docp)
    X = reduce(vcat, [permutedims(collect(CD.get_OCP_state_at_time_step(full, docp, i))) for i in eachindex(T)])
    U = [only(CD.get_OCP_control_at_time_step(full, docp, i)) for i in 1:17]
    stage_rows = []
    disc = CD.disc_model(docp)
    # Reconstruye las tres etapas internas desde sus derivadas de colocación.
    for i in 1:17, j in 1:disc.stage
        state = collect(CD.get_OCP_state_at_time_step(full, docp, i))
        h = T[i + 1] - T[i]
        # Usa exactamente la matriz de Butcher empleada por CTDirect.
        for l in 1:disc.stage
            state .+= h * disc.butcher_a[j, l] .* CD.get_stagevars_at_time_step(full, docp, i, l)
        end
        push!(stage_rows, vcat(T[i] + h * disc.butcher_c[j], state))
    end
    stages = reduce(vcat, permutedims.(stage_rows))
    return (U=U, T=T, X=X, stages=stages, full=full, stats=stats)
end

# Resuelve desde la misma semilla y conserva el estado nativo de Ipopt y su archivo de registro.
function resolver(docp, seed, log_path; print_level=5)
    copyto!(docp.nlp.meta.x0, seed)
    # Ipopt solo admite ASCII en opciones de texto; el nombre relativo evita el acento de la ruta.
    stats = cd(dirname(log_path)) do
        NLPModelsIpopt.ipopt(docp.nlp; tol=1e-10, max_iter=1000,
            print_level=print_level, bound_relax_factor=0.0,
            output_file=basename(log_path), file_print_level=5)
    end
    return extraer_solucion(docp, stats)
end

# Estima la estacionariedad del costo reintegrado con perturbaciones de controles anuales.
function gradiente_continuo(U, data)
    gradient = zeros(17)
    h = 1e-4
    # Las perturbaciones se aplican a un año cada vez; nunca se ejecuta otro optimizador.
    for i in eachindex(U)
        plus, minus = copy(U), copy(U)
        plus[i] += h
        minus[i] -= h
        if -1 <= minus[i] && plus[i] <= 1
            gradient[i] = (FIJOS.simular(plus, data).final[16] - FIJOS.simular(minus, data).final[16]) / (2h)
        else
            error("La comprobación central requiere una solución interior")
        end
    end
    return gradient
end

include("validacion_y_resultados.jl")
include("figuras_j2.jl")

end # module OptimizacionJ2E1
