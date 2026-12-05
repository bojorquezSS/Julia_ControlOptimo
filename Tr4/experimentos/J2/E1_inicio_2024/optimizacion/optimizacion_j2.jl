module OptimizacionJ2E1

using OptimalControl, NLPModelsIpopt, ForwardDiff, LinearAlgebra, TOML, SHA, Dates
include(joinpath(@__DIR__, "..", "j2_controles_fijos.jl"))
const FIJOS = Tr4J2E1
const CD = OptimalControl.CTDirect
const NM = CD.NLPModels
const RAIZ_TR4 = FIJOS.RAIZ_TR4
const RAIZ_FIGURAS = joinpath(RAIZ_TR4, "figuras", "J2", "E1_inicio_2024")
include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "problema_optimo.jl"))
include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "discretizacion_optimizacion.jl"))
const ETAPA2 = joinpath(@__DIR__, "..", "resultados", "run_20261204T030659601Z")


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
        own = any(root -> first(splitpath(relpath(folder, root))) != "..", (@__DIR__, RAIZ_FIGURAS, joinpath(RAIZ_TR4, "organizacion")))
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
