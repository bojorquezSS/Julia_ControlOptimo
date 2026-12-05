module Tr4ControlDirecto

# 1. Dependencias, estados y control.
# Estados normalizados: Sf, Vf, If, L, H, Cf, Sm e Im; z acumula el costo.
# El control u es una tasa efectiva de vacunación femenina en año⁻¹, constante por año.
using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, TOML, SHA, Dates
include("f0_f1.jl")
using .Tr4F0F1
include(joinpath(@__DIR__, "configuracion_control", "J1", "configuracion_control.jl"))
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

include(joinpath(@__DIR__, "configuracion_control", "J1", "problema_control.jl"))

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
