# Conserva las definiciones originales de J2-E1; se incluye dentro de Tr4J2E1.
const ANIOS = 2024:2040
const PESOS = (10.0, 10.0, 3.0, 3.0, 1.0)
const B2 = 6.0
const NOMBRES_FLUJOS = ("HPV_f", "HPV_m", "LSIL", "HSIL", "CC")
const OPCIONES = (reltol=1e-11, abstol=1e-13, dtmax=0.1)

# Convierte el 100 % nominal ponderado en una tasa anual finita, con un solo peso.
function referencia_anual(year::Integer, data)
    year in ANIOS || throw(ArgumentError("J2-E1 solo admite 2024–2040"))
    return Tr4Configuracion.Tr4DatosF1.referencia_cobertura(year,data,1.0;verificar_peso_guardado=true)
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
