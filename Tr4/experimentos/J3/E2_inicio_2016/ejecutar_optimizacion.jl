# Exige un diagnóstico previo aceptado; la inicialización principal siempre es cero.
length(ARGS) == 1 || error("Uso: ejecutar_optimizacion.jl carpeta_validacion_previa")
include("j3_e2.jl")
Tr4J3E2.ejecutar_optimizacion(abspath(ARGS[1]))
