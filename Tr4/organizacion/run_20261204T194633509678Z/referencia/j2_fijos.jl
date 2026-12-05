module Tr4J2E1

using OrdinaryDiffEq, TOML, SHA, Dates

const RAIZ_TR4 = normpath(joinpath(@__DIR__, "..", "..", ".."))
# Reutiliza los módulos originales en un espacio propio; no carga el motor de optimización.
include(joinpath(RAIZ_TR4, "f0_f1.jl"))
include(joinpath(RAIZ_TR4, "configuracion_control.jl"))
using .Tr4F0F1
using .Tr4Configuracion

const ANIOS = 2024:2040
const PESOS = (10.0, 10.0, 3.0, 3.0, 1.0)
const B2 = 6.0
const NOMBRES_FLUJOS = ("HPV_f", "HPV_m", "LSIL", "HSIL", "CC")
const OPCIONES = (reltol=1e-11, abstol=1e-13, dtmax=0.1)

export cargar_f1, referencia_anual, tasa_aplicada, validar_controles,
       flujos_j2, simular, ejecutar_validacion

# Recupera F1 y el estado histórico guardado, sin recalibrar ni renormalizar.
function cargar_f1()
    cfg = ConfiguracionControl()
    data = cargar_datos(cfg)
    estado_inicio(data, cfg) == data.raw["state_2024"] || error("CI F1 inconsistentes")
    return data
end

# Convierte el 100 % nominal ponderado en una tasa anual finita, con un solo peso.
function referencia_anual(year::Integer, data)
    year in ANIOS || throw(ArgumentError("J2-E1 solo admite 2024–2040"))
    row = data.demographic[year - 2016 + 1]
    w = row["P15_19_f"] / row["P15_49_f"]
    0 < w < 1 && isfinite(w) || error("Peso poblacional inválido")
    w == row["w_f"] || error("El cociente poblacional difiere del peso preservado")
    return (c_nominal=1.0, w=w, c_ponderada=w, T_v=1.0, k_ref=-log1p(-w))
end

# Aplica la desviación relativa; no limita la cobertura nominal equivalente.
function tasa_aplicada(year::Integer, u::Real, data)
    isfinite(u) && -1 <= u <= 1 || throw(ArgumentError("Se requiere -1 <= u_f <= 1"))
    return (1 + u) * referencia_anual(year, data).k_ref
end

# Exige exactamente diecisiete controles anuales finitos dentro de sus cotas.
function validar_controles(U)
    length(U) == length(ANIOS) || throw(DimensionMismatch("Se requieren 17 controles"))
    all(u -> u isa Real && isfinite(u) && -1 <= u <= 1, U) ||
        throw(ArgumentError("Controles anuales inválidos"))
    return Float64.(U)
end

# Conserva los cinco flujos epidemiológicos de J1 y el flujo agregado k_f*S_f.
function flujos_j2(t, x, u, year, data)
    p = tasas_control(t, data; annual_year=year)
    Sf, Vf, If, L, H, Cf, Sm, Im = x
    Nf, Nm = Sf + Vf + If + L + H + Cf, Sm + Im
    lf = p.beta_f * Im / max(Nm, eps(Float64))
    lm = p.beta_m * (If + L + H) / max(Nf, eps(Float64))
    q = [lf * (Sf + (1 - p.eV) * Vf), lm * Sm, p.PL * If, p.PH * L, p.PrC * H]
    return (epidemiologicos=q, vacunacion=tasa_aplicada(year, u, data) * Sf,
            penalizacion=(B2 / 2) * u^2)
end

# Evalúa las ocho ecuaciones originales y ocho contadores exclusivamente diagnósticos.
function dinamica_diagnostica!(dy, y, par, t)
    x = view(y, 1:8)
    dy[1:8] .= tr4_rhs_controlado(t, x, par.parametros, par.k_f)
    f = flujos_j2(t, x, par.u, par.year, par.data)
    dy[9:13] .= f.epidemiologicos                  # Incidencias acumuladas sin ponderar.
    dy[14] = f.vacunacion                          # Entradas acumuladas a Vf.
    dy[15] = f.penalizacion
    dy[16] = sum(PESOS .* f.epidemiologicos) + f.penalizacion
    return nothing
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
