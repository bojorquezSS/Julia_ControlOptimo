# Conserva literalmente los flujos, el objetivo y las restricciones originales de J1.
# 3. Flujos epidemiológicos penalizados.
# Calcula flujos de nuevos casos con las mismas fuerzas de infección y normalización de Tr4.
function flujos_nuevos(t,x,data;annual_year=nothing)
    q = tasas_control(t,data;annual_year=annual_year)
    Sf,Vf,If,L,H,Cf,Sm,Im = x
    Nf, Nm = Sf+Vf+If+L+H+Cf, Sm+Im
    lambda_f = q.beta_f*(Im/max(Nm,eps(Float64))) # Transmisión hacia mujeres, protección original.
    lambda_m = q.beta_m*((If+L+H)/max(Nf,eps(Float64))) # CC queda fuera del numerador infectante.
    return (q_If=lambda_f*(Sf+(1-q.eV)*Vf), q_Im=lambda_m*Sm,
            q_L=q.PL*If, q_H=q.PH*L, q_C=q.PrC*H)
end

# 4. Función de costo instantáneo.
# Separa las seis contribuciones del costo para estudiar la prioridad efectiva obtenida.
function componentes_costo(t,x,u,data,cfg;annual_year=nothing)
    f = flujos_nuevos(t,x,data;annual_year=annual_year)
    year = annual_year === nothing ? cfg.año_inicio+indice_anual(t,cfg)-1 : annual_year
    w = data.demographic[year-2016+1]["w_f"]
    u_max = cobertura_a_tasa(cfg.c_max,w,cfg.T_v) # La tasa ya incorpora el peso; no se pondera u*Sf otra vez.
    A = cfg.pesos
    return [A.A_If*f.q_If, A.A_Im*f.q_Im, A.A_L*f.q_L,
            A.A_H*f.q_H, A.A_C*f.q_C, (A.B/2)*(u/u_max)^2]
end

# 5. Dinámica aumentada de Mayer: x' = F0(t,x,p) + u F1(x), z' = costo.
# Agrega únicamente z'=L al campo validado de ocho estados, sin reescribir sus ecuaciones.
function dinamica_mayer(t,y,u,data,cfg;annual_year=nothing)
    x = view(y,1:8)
    p = parametros_control(data;annual_year=annual_year)
    dx = tr4_rhs_controlado(t,x,p,escalar(u))
    L = sum(componentes_costo(t,x,escalar(u),data,cfg;annual_year=annual_year))
    return vcat(dx,L) # Los flujos siguen normalizados; no se multiplican por 100,000.
end

# 6. Declaración del problema de control óptimo.
# Declara Mayer, restricciones y dinámica siguiendo la organización del ejemplo Goddard.
function construir_problema(data,cfg=ConfiguracionControl();estado_explicito=nothing)
    t0,tf = cfg.año_inicio-2016.,cfg.año_terminal-2016.
    initial = vcat(estado_inicio(data,cfg;estado_explicito=estado_explicito),0.)
    rhs = (tt,xx,uu) -> dinamica_mayer(tt,xx,uu,data,cfg) # Utiliza exclusivamente vacunación femenina.
    bound = tt -> limite_control(tt,data,cfg)
    ocp = @def begin
        t ∈ [t0, tf], time

        x = (Sf, Vf, If, L, H, Cf, Sm, Im, z) ∈ R^9, state
        u ∈ R, control

        x(t0) == initial

        Sf(t) ≥ 0
        Vf(t) ≥ 0
        If(t) ≥ 0
        L(t) ≥ 0
        H(t) ≥ 0
        Cf(t) ≥ 0
        Sm(t) ≥ 0
        Im(t) ≥ 0
        u(t) ≥ 0
        u(t)-bound(t) ≤ 0

        ẋ(t) == rhs(t,x(t),u(t))

        z(tf) → min
    end
    # No añade Nf=1 ni Nm=1 como igualdades redundantes; se verifican numéricamente.
    return ocp
end
