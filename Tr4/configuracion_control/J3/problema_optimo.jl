# Reutiliza literalmente el campo y los contadores canónicos de J2; orden Mayer: x, z, Q_vac.
function dinamica_mayer_j3(t, y, control, data, cfg; annual_year=nothing)
    u = control isa Number ? control : only(control)
    year = annual_year === nothing ? 2024 + FIJOS.Tr4Configuracion.indice_anual(t, cfg) - 1 : annual_year
    par = (data=data, year=year, u=u, k_f=(1 + u) * referencia_anual(year, data).k_ref,
        parametros=FIJOS.Tr4Configuracion.parametros_control(data; annual_year=year))
    dy = Vector{promote_type(eltype(y), typeof(u))}(undef, 16)
    FIJOS.dinamica_diagnostica!(dy, y, par, t)
    return vcat(dy[1:8], dy[16], dy[14])
end

# Declara las ocho variables físicas y los dos contadores; las capacidades entre nodos se añaden al NLP.
function construir_problema_j3(data, cfg)
    initial = vcat(data.raw["state_2024"], 0.0, 0.0)
    rhs = (t, x, u) -> dinamica_mayer_j3(t, x, u, data, cfg)
    return @def begin
        t ∈ [8.0, 25.0], time
        x = (Sf, Vf, If, L, H, Cf, Sm, Im, z, Qvac) ∈ R^10, state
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
end
