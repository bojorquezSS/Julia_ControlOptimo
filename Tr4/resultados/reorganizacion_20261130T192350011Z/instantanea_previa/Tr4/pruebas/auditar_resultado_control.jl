include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
using .Tr4ControlDirecto
# Completa la trazabilidad de una ejecución ya resuelta sin volver a invocar Ipopt.
function auditar_existente(folder)
    cfg=ConfiguracionControl()
    data=cargar_datos(cfg)
    report=Tr4ControlDirecto.TOML.parsefile(joinpath(folder,"validacion.toml"))
    report["accepted"] && all(values(report["checks"])) || error("La ejecución no fue aceptada")
    Tr4ControlDirecto.registrar_fuentes(folder,data,cfg)
    println("Manifiesto guardado; fuentes protegidas sin cambios.")
end
length(ARGS)==1 || error("Indique la carpeta de resultados que se desea auditar")
auditar_existente(ARGS[1])

