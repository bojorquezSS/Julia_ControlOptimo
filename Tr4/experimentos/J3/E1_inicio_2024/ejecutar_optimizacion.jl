# Exige un informe previo aceptado antes de resolver J3-E1.
length(ARGS) == 1 || error("Uso: ejecutar_optimizacion.jl carpeta_validacion_previa")
include("j3_e1.jl")
Tr4J3E1.ejecutar_optimizacion(abspath(ARGS[1]))
