module Tr4Configuracion
using TOML, SHA
using ..Tr4F0F1

# Carga el proveedor comun sin importar decisiones de otro problema.
include(joinpath(@__DIR__, "..", "..", "src", "datos", "f1.jl"))
export ConfiguracionControl, cargar_datos, tasas_control, parametros_control,
       indice_anual, estado_inicio, verificar_fuentes, años_control

# Mantiene el calendario y la entrada F1 de J2 sin importar las decisiones de control de J1.
Base.@kwdef struct ConfiguracionControl
    año_inicio::Int = 2024
    año_terminal::Int = 2041
    instantanea::String = joinpath(@__DIR__, "datos_f1.toml")
end

# Conserva los auxiliares de nombres y calendario del proveedor original.
a_namedtuple(d) = Tr4DatosF1.a_namedtuple(d)
años_control(cfg) = Tr4DatosF1.años_control(cfg)

# Lee un CSV numérico original sin redondear ni renormalizar sus estados.
function leer_historia(path)
    return Tr4DatosF1.leer_historia(path, COMPARTIMENTOS)
end

# Comprueba huellas antes y después de las operaciones para proteger fuentes e historia.
function verificar_fuentes(data)
    return Tr4DatosF1.verificar_fuentes(data)
end

# Carga únicamente F1 recalibrado y conserva todos los datos necesarios para auditar su procedencia.
function cargar_datos(cfg=ConfiguracionControl())
    2016 <= cfg.año_inicio < cfg.año_terminal <= 2041 ||
        throw(ArgumentError("El intervalo debe usar años completos de las tablas 2016–2040"))
    return Tr4DatosF1.cargar_datos(cfg, Tr4F0F1)
end

# Selecciona el año por la convención derecha; el punto terminal pertenece al último intervalo.
function indice_anual(t,cfg)
    return Tr4DatosF1.indice_anual(t,cfg)
end

# Evalúa las tasas sin extrapolar la epidemiología central ni cambiar las constantes F1.
function tasas_control(t,data; annual_year=nothing)
    return Tr4DatosF1.tasas_control(t,data,Tr4F0F1;annual_year=annual_year)
end

# Adapta el proveedor a la interfaz ya validada de la dinámica diferenciada.
function parametros_control(data;annual_year=nothing)
    return Tr4DatosF1.parametros_control(data,Tr4F0F1;annual_year=annual_year)
end

# Recupera el estado guardado de intervención o exige uno explícito si excede la historia disponible.
function estado_inicio(data,cfg;estado_explicito=nothing)
    return Tr4DatosF1.estado_inicio(data,cfg;estado_explicito=estado_explicito)
end
end
