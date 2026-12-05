module Tr4J2E1

using OrdinaryDiffEq, TOML, SHA, Dates

const RAIZ_TR4 = normpath(joinpath(@__DIR__, "..", "..", ".."))
# Reutiliza los módulos originales en un espacio propio; no carga el motor de optimización.
include(joinpath(RAIZ_TR4, "f0_f1.jl"))
include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "datos_f1.jl"))
using .Tr4F0F1
using .Tr4Configuracion
include(joinpath(RAIZ_TR4, "configuracion_control", "J2", "configuracion_control.jl"))



export cargar_f1, referencia_anual, tasa_aplicada, validar_controles,
       flujos_j2, simular, ejecutar_validacion

# Recupera F1 y el estado histórico guardado, sin recalibrar ni renormalizar.
function cargar_f1()
    cfg = ConfiguracionControl()
    data = cargar_datos(cfg)
    estado_inicio(data, cfg) == data.raw["state_2024"] || error("CI F1 inconsistentes")
    return data
end











# Integra años completos con el proveedor izquierdo en cada cierre y arrastra todos los valores.
function simular(U, data; algoritmo=Vern9(), opciones=OPCIONES)
    values = validar_controles(U)
    initial = copy(data.raw["state_2024"])
    state = vcat(initial, zeros(8))
    segments = Any[]
    # Reinicia únicamente el integrador; los estados y contadores nunca se reinicializan.
    for (i, year) in enumerate(ANIOS)
        par = (data=data, year=year, u=values[i], k_f=tasa_aplicada(year, values[i], data),
               parametros=parametros_control(data; annual_year=year))
        problem = ODEProblem(dinamica_diagnostica!, copy(state),
                             (Float64(year - 2016), Float64(year - 2015)), par)
        sol = solve(problem, algoritmo; opciones..., dense=true, save_everystep=true)
        string(sol.retcode) == "Success" || error("Falló la integración de $year: $(sol.retcode)")
        push!(segments, sol)
        state = copy(sol.u[end])
    end
    return (U=values, segmentos=segments, inicial=initial, final=state)
end

include("validacion_fija.jl")

end # module Tr4J2E1
