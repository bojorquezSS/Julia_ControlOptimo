# Exige la carpeta explícita de controles fijos aceptados antes de cargar y ejecutar el optimizador.
length(ARGS) == 1 || error("Uso: ejecutar_optimizacion.jl carpeta_controles_fijos")
include("optimizacion_e2.jl")
OptimizacionJ2E2.ejecutar(abspath(ARGS[1]))
