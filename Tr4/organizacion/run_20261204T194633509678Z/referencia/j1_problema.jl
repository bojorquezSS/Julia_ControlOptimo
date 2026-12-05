module Tr4ControlDirecto

# 1. Dependencias, estados y control.
# Estados normalizados: Sf, Vf, If, L, H, Cf, Sm e Im; z acumula el costo.
# El control u es una tasa efectiva de vacunación femenina en año⁻¹, constante por año.
using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, TOML, SHA, Dates
include("f0_f1.jl")
using .Tr4F0F1
include("configuracion_control.jl")
using .Tr4Configuracion

export ConfiguracionControl, cargar_datos, construir_problema, resolver_control,
       seleccionar_experimento, flujos_nuevos, componentes_costo, dinamica_mayer,
       control_anual, reintegrar, validar_solucion

# 2. Parámetros, horizonte y condiciones iniciales.
# E1: 2024–2040, t ∈ [8,25], 17 tasas; CI del histórico F1 en t=8.
# E2: 2016–2040, t ∈ [0,25], 25 tasas; CI originales F1 de 2016.
# El instante terminal es el inicio de 2041 para incluir todo 2040.
# Los perfiles conservan pesos, tablas temporales, límites y tolerancias originales.
# Seleccione :E1 o :E2; un argumento de consola puede sustituir esta selección.
const EXPERIMENTO_PREDETERMINADO = :E1
# Pesos exploratorios: A_If=A_Im=10, A_L=A_H=3, A_C=1 y B=6.
# Cobertura máxima nominal: 0.99; duración de referencia de vacunación: un año.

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

# Los auxiliares contienen infraestructura; las ecuaciones y el objetivo están arriba.
include("discretizacion_control.jl")
include("validacion_control.jl")
include("resultados_control.jl")
include("graficar_control.jl")

# 7. Método directo con malla original E1 o reducción anual exacta en E2.
# 8. Validación independiente y almacenamiento en una carpeta nueva.
# Verifica por defecto los controles aceptados; optimizar requiere una opción explícita.
function resolver_control(experimento::Symbol=EXPERIMENTO_PREDETERMINADO; optimizar=false, generar_figuras=true, carpeta=nothing)
    seleccion = seleccionar_experimento(experimento)
    contexto = preparar_ejecucion(seleccion; optimizar=optimizar, carpeta=carpeta)
    data, cfg = contexto.datos, contexto.cfg
    if !optimizar
        return validar_referencia(contexto)
    end
    problema = construir_problema(data,cfg)
    resultado = resolver_discretizado(problema,data,cfg,seleccion)
    replay = reintegrar(resultado.U,data,cfg)
    validation = validar_ejecucion(resultado,replay,data,cfg,seleccion)
    folder = guardar_ejecucion(contexto,resultado,replay,validation;generar_figuras=generar_figuras)
    return (solution=resultado.solution,U=resultado.U,replay=replay,validation=validation,folder=folder)
end

end # Módulo Tr4ControlDirecto.

# Selecciona explícitamente E1 o E2 y verifica sus resultados sin optimizar por defecto.
if abspath(PROGRAM_FILE) == @__FILE__
    all(a -> a in ("E1","E2","--optimizar"),ARGS) || error("Uso: tr4_control_directo.jl E1|E2 [--optimizar]")
    ids = filter(a -> a in ("E1","E2"),ARGS)
    length(ids) <= 1 || error("Seleccione un solo experimento")
    experimento = isempty(ids) ? Tr4ControlDirecto.EXPERIMENTO_PREDETERMINADO : Symbol(only(ids))
    resultado = Tr4ControlDirecto.resolver_control(experimento;optimizar="--optimizar" in ARGS)
    println("Informe guardado en: ",resultado.folder)
end
