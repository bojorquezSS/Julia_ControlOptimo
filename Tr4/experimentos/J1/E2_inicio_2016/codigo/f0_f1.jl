"""
Campo vectorial de Tr4 para HPV y CC, sin problema de optimización.
Fuente: Python_HPV/src/hpv/models/tr4/equations.py, derivatives (líneas 58–79).
Orden: (Sf,Vf,If,L,H,Cf,Sm,Im). Tiempo en años desde 2016; u=k_f en año⁻¹.
"""
module Tr4F0F1

export F0, F1, tr4_rhs_controlado, ParametrosTr4, tasas_en,
       SegmentoTr4, ProveedorSeleccionadoTr4, parametros_seleccionados,
       COMPARTIMENTOS, NOMBRES_TASAS

const COMPARTIMENTOS = (:Sf, :Vf, :If, :L, :H, :Cf, :Sm, :Im)
const NOMBRES_TASAS = (:A_f, :A_m, :J_d, :J_df, :J_dm, :PL, :PH, :PrC,
                      :gamma_f, :gamma_m, :r_I, :r_L, :eV, :beta_f, :beta_m, :k_f)
# Constante deliberadamente idéntica a np.finfo(float).eps, incluso con otros tipos.
const EPS_PYTHON = eps(Float64)
const MODOS = (:original, :constant_population, :constant_population_differentiated)

"""
    ParametrosTr4(tasas; modo_demografico)

Agrupa tasas instantáneas (NamedTuple) o un proveedor invocable tasas(t).
El modo demográfico es obligatorio: no selecciona implícitamente central, F1 o G.
Los campos de tasas conservan los nombres Python de NOMBRES_TASAS.
F0 no utiliza k_f: la vacunación se aporta exclusivamente mediante u.
No convierte estados ni parámetros a Float64.
"""
struct ParametrosTr4{P}
    tasas::P
    modo_demografico::Symbol
    function ParametrosTr4(tasas::P; modo_demografico::Symbol) where {P}
        modo_demografico in MODOS || throw(ArgumentError("Modo demográfico desconocido"))
        new{P}(tasas, modo_demografico)
    end
end

"""Evalúa el proveedor temporal o devuelve las tasas instantáneas sin conversión."""
tasas_en(t, p::ParametrosTr4) = p.tasas isa NamedTuple ? p.tasas : p.tasas(t)

function verificar_estado(x)
    length(x) == 8 || throw(DimensionMismatch("Tr4 requiere ocho estados"))
    all(isfinite, x) || throw(ArgumentError("Los estados deben ser finitos"))
    return nothing
end

"""
    F0(t, x, p::ParametrosTr4)

Devuelve las ocho derivadas sin los términos -k_f*Sf y +k_f*Sf.
Conserva transmisión, recuperación, progresión y mortalidad de Python.
Nf incluye Cf; la infectividad femenina incluye If+L+H y excluye Cf.
Protege los denominadores con max(N, eps(Float64)), sin recortar estados.
En demografía diferenciada: Af=J_df*(Nf-Cf)+J_d*Cf, Am=J_dm*Nm, d=J_d.
La diferenciación automática es local a cada tramo y rama de max; no se
suavizan los saltos históricos ni el umbral numérico.
"""
function F0(t, x, p::ParametrosTr4)
    verificar_estado(x)
    q = tasas_en(t, p)
    Sf, Vf, If, L, H, Cf, Sm, Im = x
    Nf = Sf + Vf + If + L + H + Cf
    Nm = Sm + Im
    Nf_safe = max(Nf, EPS_PYTHON)
    Nm_safe = max(Nm, EPS_PYTHON)
    df, dm, d = q.J_df, q.J_dm, q.J_d
    lambdaf = q.beta_f * (Im / Nm_safe)
    lambdam = q.beta_m * ((If + L + H) / Nf_safe)
    if p.modo_demografico === :original
        A_f, A_m = q.A_f, q.A_m
    elseif p.modo_demografico === :constant_population_differentiated
        A_f = q.J_df * (Nf - Cf) + q.J_d * Cf
        A_m = q.J_dm * Nm
    else # :constant_population; mismo cambio de mortalidad CC que en Python.
        A_f, A_m, d = q.J_df * Nf, q.J_dm * Nm, q.J_df
    end
    return [
        A_f + q.gamma_f*If - (lambdaf + df)*Sf,
        -(lambdaf*(1-q.eV) + df)*Vf,
        lambdaf*(Sf+(1-q.eV)*Vf) + q.r_I*L - (q.PL+q.gamma_f+df)*If,
        q.PL*If + q.r_L*H - (q.r_I+q.PH+df)*L,
        q.PH*L - (q.r_L+q.PrC+df)*H,
        q.PrC*H - d*Cf,
        A_m + q.gamma_m*Im - (lambdam+dm)*Sm,
        lambdam*Sm - (q.gamma_m+dm)*Im,
    ]
end

"""
    F1(x)

Dirección de vacunación femenina: (-Sf,Sf,0,0,0,0,0,0).
Los ceros conservan el tipo del estado, incluidos números duales.
"""
function F1(x)
    verificar_estado(x)
    Sf = x[1]
    z = zero(Sf)
    return [-Sf, Sf, z, z, z, z, z, z]
end

"""
    tr4_rhs_controlado(t, x, p, u)

Reconstruye F0(t,x,p) + u*F1(x), con u escalar en año⁻¹.
u es el valor instantáneo; si se dispone de una función, pasar u(t).
No impone límites, horizonte, objetivo ni condiciones de optimización.
"""
tr4_rhs_controlado(t, x, p::ParametrosTr4, u::Number) = F0(t, x, p) + u * F1(x)

"""
Nodos de un proveedor histórico: años consecutivos, matriz [J_df J_dm J_d]
y tasas históricas k_f ya ponderadas. No vuelve a convertir coberturas.
"""
struct SegmentoTr4{Y,D,K}
    years::Y
    demographic::D
    k_f::K
    function SegmentoTr4(years, demographic, k_f)
        n = length(years)
        n > 0 && all(diff(years) .== 1) ||
            throw(ArgumentError("Los años del segmento deben ser consecutivos"))
        size(demographic) == (n, 3) && length(k_f) == n ||
            throw(DimensionMismatch("Nodos demográficos y vacunación desalineados"))
        new{typeof(years),typeof(demographic),typeof(k_f)}(years, demographic, k_f)
    end
end

"""
    ProveedorSeleccionadoTr4(theta, conditioning, segmentos)

Proveedor específico de F1/G seleccionados: parámetros físicos con nombres
If0,L0,H0,beta_f1,beta_m1,a2,a3,a4,PL1,PH1,PrC1,b2,b3,b4; constantes
gamma_f,gamma_m,r_I,r_L,eV; segmentos 2016–2021 y 2022–2023.
El llamador debe suministrar un conjunto coherente y declarar su procedencia.
No lee resultados, no calibra y no selecciona valores predeterminados.
Su calendario histórico de datos no define un horizonte de optimización.
"""
struct ProveedorSeleccionadoTr4{T,C,S}
    theta::T
    conditioning::C
    segmentos::S
    function ProveedorSeleccionadoTr4(theta, conditioning, segmentos)
        length(segmentos) == 2 ||
            throw(ArgumentError("F1/G requieren dos segmentos"))
        collect(segmentos[1].years) == collect(2016:2021) &&
            collect(segmentos[2].years) == collect(2022:2023) ||
            throw(ArgumentError("El calendario seleccionado debe ser 2016–2023"))
        new{typeof(theta),typeof(conditioning),typeof(segmentos)}(theta, conditioning, segmentos)
    end
end

"""
    parametros_seleccionados(t, proveedor; annual_year=nothing)

Reproduce families/f.py:parameter_at y joint_temporal_calibration.py:parameter_at.
Interpola demografía dentro del segmento y mantiene su nodo final durante
2021 y 2023. k_f y multiplicadores se fijan por año.
annual_year permite evaluar el cierre del intervalo con su proveedor izquierdo;
por ejemplo t=6, annual_year=2021 conserva el proveedor que termina en 2022.
Sin annual_year se usa la convención derecha, salvo t=8, cierre de 2023.
No extrapola más allá del calendario histórico [0,8].
Evita convertir t o los parámetros duales a Float64 o Int.
"""
function parametros_seleccionados(t, proveedor::ProveedorSeleccionadoTr4; annual_year=nothing)
    0 <= t <= 8 || throw(DomainError(t, "Fuera del calendario histórico seleccionado"))
    if annual_year === nothing
        year = 2023
        # Compara 2016+t para conservar el redondeo calendario de Python.
        for y in 2016:2022
            if 2016 + t < y + 1
                year = y
                break
            end
        end
    else
        annual_year isa Integer && 2016 <= annual_year <= 2023 ||
            throw(ArgumentError("annual_year debe estar entre 2016 y 2023"))
        year = annual_year
        year - 2016 <= t <= year - 2015 ||
            throw(ArgumentError("t no pertenece al intervalo annual_year"))
    end
    s = proveedor.segmentos[year < 2022 ? 1 : 2]
    n = length(s.years)
    position = clamp(t - (first(s.years) - 2016), 0, n-1)
    i = 1
    while i < n && position >= i
        i += 1
    end
    j = min(i+1, n)
    fraction = position - (i-1)
    demo = ntuple(k -> s.demographic[i,k] +
                       fraction*(s.demographic[j,k]-s.demographic[i,k]), 3)
    df, dm, d = demo
    theta, c = proveedor.theta, proveedor.conditioning
    a = year < 2019 ? 1 : year < 2020 ? theta.a2 : year < 2022 ? theta.a3 : theta.a4
    b = year < 2019 ? 1 : year < 2020 ? theta.b2 : year < 2022 ? theta.b3 : theta.b4
    return (
        A_f=zero(df), A_m=zero(dm), J_d=d, J_df=df, J_dm=dm,
        PL=theta.PL1*b, PH=theta.PH1*b, PrC=theta.PrC1*b,
        gamma_f=c.gamma_f, gamma_m=c.gamma_m, r_I=c.r_I, r_L=c.r_L, eV=c.eV,
        beta_f=theta.beta_f1*a, beta_m=theta.beta_m1*a,
        k_f=s.k_f[year-first(s.years)+1],
    )
end

(p::ProveedorSeleccionadoTr4)(t) = parametros_seleccionados(t, p)

end # module

