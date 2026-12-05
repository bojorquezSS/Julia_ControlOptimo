# Conserva el problema original; se incluye dentro de OptimizacionJ2E1.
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
