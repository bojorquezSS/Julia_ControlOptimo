
# ==========================================================
# GODDARD - METODO DIRECTO
# Control Toolbox / OptimalControl.jl
# ==========================================================

using OptimalControl # Permite definir matemáticamente el problema de control óptimo y acceder al solucionador directo.
using NLPModelsIpopt # Proporciona la interfaz con Ipopt, que resuelve el problema de optimización no lineal.
using Plots          # Genera y guarda las gráficas de las soluciones.

# 1. Condiciones iniciales y restricciones
# r(t) - Posición radial del cohete, que utilizamos para representar su altitud.
# v(t) - Velocidad vertical.
# m(t) - Masa del cohete.

# 1.1. CI
t0 = 0.0
r0 = 1.0  
v0 = 0.0   
m0 = 1.0  

# 1.2. Restricciones
vmax = 0.1  # Limite de velocidad.
mf = 0.6    # condicion final. El cohete debe terminar el intervalo de optimización con una masa igual al 60 % de su masa inicial.

# 2. Parametros del modelo
# Estos se consideran cte durante la simulación.
Cd = 310.0  # Resistencia aerodinámica.
Tmax = 3.5  # Empuje máximo disponible.
β = 500.0   # Decaimiento exponencial de la resistencia con la altitud.
b = 2.0     # Coeficiente de consumo de masa asociado al empuje.

# 3. Dinamica del sistema
# Se busca escribir el sistema como: Sistema afín en el control
# \dot{x}(t) = F0( x(t) + u(t)F1x(t) )
# Significa que el control aparece multiplicando a una función del estado, sin potencias ni funciones no lineales de u.

# Resistencia aerodinámica del cohete.
function F0(x)
    r, v, m = x
    D = Cd * v^2 * exp(-β * (r - 1))
    return [v, -D/m - 1/r^2, 0]
end

# Dinamica que depende del cotrol
function F1(x)
    r, v, m = x
    return [0, Tmax/m, -b*Tmax]
end

# 4. Problema de control optimo

goddard = @def begin

    tf ∈ R, variable
    t ∈ [t0, tf], time

    x = (r, v, m) ∈ R³, state
    u ∈ R, control

    x(t0) == [r0, v0, m0]
    m(tf) == mf

    0 ≤ u(t) ≤ 1
    r(t) ≥ r0
    0 ≤ v(t) ≤ vmax

    ẋ(t) == F0(x(t)) + u(t) * F1(x(t))

    -r(tf) → min

end

# 5. Resolver por el metodo directo

println("Iniciando optimizacion de Goddard...")

direct_sol = solve(goddard; grid_size=250)

println("Optimizacion terminada.")

# 6. Generar figura

plt = plot(
    direct_sol,
    label="Metodo directo",
    size=(800, 800)
)

display(plt)

# 7. Guardar figura 

carpeta_figuras = joinpath(@__DIR__, "..", "figuras")

mkpath(carpeta_figuras)

archivo = joinpath(
    carpeta_figuras,
    "Goddard_metodo_directo.png"
)

savefig(plt, archivo)

println("Figura guardada en: ", archivo)
