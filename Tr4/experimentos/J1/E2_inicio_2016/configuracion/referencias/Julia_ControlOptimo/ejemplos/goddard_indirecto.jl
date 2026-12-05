
# ==========================================================
# GODDARD - METODO INDIRECTO
# Principio del maximo de Pontryagin
# Control Toolbox / Julia
# ==========================================================

using OptimalControl
using OrdinaryDiffEq
using MINPACK
using DifferentiationInterface
import ForwardDiff
using LinearAlgebra: norm
using Plots

# 1. Recuperar el problema y la solucion directa

include(joinpath(@__DIR__, "goddard_directo.jl"))

println("\nPreparando el metodo indirecto...")

# 2. Analisis de la solucion directa

t = time_grid(direct_sol)
x = state(direct_sol)
u = control(direct_sol)
p = costate(direct_sol)

H0 = Lift(F0)
H1 = Lift(F1)

φ(ti) = H1(x(ti), p(ti))
g(x) = vmax - x[2]

# 3. Leyes de control y derivadas de Lie

u0 = 0
u1 = 1

H01 = @Lie {H0, H1}
H001 = @Lie {H0, H01}
H101 = @Lie {H1, H01}

us(x, p) = -H001(x, p) / H101(x, p)
ub(x) = -(F0 ⋅ g)(x) / (F1 ⋅ g)(x)

μ(x, p) = H01(x, p) / (F1 ⋅ g)(x)

# 4. Flujos de los cuatro arcos

f0 = Flow(goddard, (x, p, tf) -> u0)
f1 = Flow(goddard, (x, p, tf) -> u1)
fs = Flow(goddard, (x, p, tf) -> us(x, p))

fb = Flow(
    goddard,
    (x, p, tf) -> ub(x),
    (x, u, tf) -> g(x),
    (x, p, tf) -> μ(x, p)
)

# 5. Funcion de disparo

x0 = [r0, v0, m0]

function shoot!(s, p0, t1, t2, t3, tf)

    x1, p1 = f1(t0, x0, p0, t1)
    x2, p2 = fs(t1, x1, p1, t2)
    x3, p3 = fb(t2, x2, p2, t3)
    xf, pf = f0(t3, x3, p3, tf)

    s[1] = xf[3] - mf
    s[2:3] = pf[1:2] - [1, 0]

    s[4] = H1(x1, p1)
    s[5] = H01(x1, p1)
    s[6] = g(x2)
    s[7] = H0(xf, pf)

end

# 6. Estimaciones iniciales del metodo directo

η = 1e-3

t13 = t[abs.(φ.(t)) .≤ η]
t23 = t[0 .≤ (g ∘ x).(t) .≤ η]

p0 = p(t0)

t1 = minimum(t13)
t2 = minimum(t23)
t3 = maximum(t23)
tf = t[end]

ξ_guess = [p0..., t1, t2, t3, tf]

println("\nEstimaciones iniciales:")
println("p0 = ", p0)
println("t1 = ", t1)
println("t2 = ", t2)
println("t3 = ", t3)
println("tf = ", tf)

# 7. Resolver el sistema de disparo con MINPACK

backend = AutoForwardDiff()

shoot!(s, ξ) = shoot!(
    s, ξ[1:3], ξ[4], ξ[5], ξ[6], ξ[7]
)

jshoot!(js, ξ) = jacobian!(
    shoot!, similar(ξ), js, backend, ξ
)

println("\nIniciando MINPACK...")

minpack_sol = fsolve(
    shoot!,
    jshoot!,
    ξ_guess,
    show_trace=true
)

ξ = minpack_sol.x

p0 = ξ[1:3]
t1, t2, t3, tf = ξ[4:end]

s = similar(ξ, 7)
shoot!(s, ξ)

println("\nRESULTADOS DEL METODO INDIRECTO")
println("p0 = ", p0)
println("t1 = ", t1)
println("t2 = ", t2)
println("t3 = ", t3)
println("tf = ", tf)
println("Norma del disparo = ", norm(s))

@assert norm(s) < 1e-6 "No convergio el metodo indirecto"

# 8. Reconstruir la solucion indirecta

f = f1 * (t1, fs) * (t2, fb) * (t3, f0)

indirect_sol = f((t0, tf), x0, p0)

# 9. Comparar graficamente los metodos

plt_comparacion = plot(
    direct_sol,
    label="Metodo directo",
    size=(900, 900)
)

plot!(
    plt_comparacion,
    indirect_sol;
    label="Metodo indirecto",
    color=2
)

display(plt_comparacion)

# 10. Guardar figura

carpeta_figuras = normpath(
    joinpath(@__DIR__, "..", "figuras")
)

mkpath(carpeta_figuras)

archivo = joinpath(
    carpeta_figuras,
    "Goddard_directo_vs_indirecto.png"
)

savefig(plt_comparacion, archivo)

println("\nFigura guardada en: ", archivo)
println("Proceso terminado.")
