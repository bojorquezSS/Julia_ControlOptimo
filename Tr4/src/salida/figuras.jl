module Tr4ExportacionFiguras

using Plots: savefig

export guardar_figura

# Exporta la figura recibida sin cambiar sus datos, escalas, etiquetas ni opciones de Plots.
# El directorio debe existir; el generador conserva la responsabilidad de crear cada ejecucion.
# Por defecto genera PNG/PDF. formatos=("png",) conserva las salidas actuales de J1.
# Mantiene el acumulador opcional de J2/J3 y devuelve las rutas absolutas generadas.
function guardar_figura(fig, folder, name, paths=String[]; formatos=("png", "pdf"))
    directory = abspath(folder)
    isdir(directory) || throw(ArgumentError("No existe el directorio de figuras: $directory"))
    name isa AbstractString && !isempty(name) && basename(name) == name &&
        name != "." && name != ".." ||
        throw(ArgumentError("El nombre de figura debe ser un nombre de archivo sin directorios"))
    extensions = Tuple(formatos)
    !isempty(extensions) && all(ext -> ext in ("png", "pdf"), extensions) &&
        length(unique(extensions)) == length(extensions) ||
        throw(ArgumentError("Los formatos deben ser png y/o pdf, sin repeticiones"))
    # Comprueba todos los destinos antes de escribir, incluso si solo existe el segundo formato.
    destinations = [joinpath(directory, name * "." * ext) for ext in extensions]
    existing = findfirst(ispath, destinations)
    existing === nothing || error("La figura ya existe: $(destinations[existing])")
    generated = String[]
    # Conserva el orden de formatos y registra solo los archivos guardados correctamente.
    for path in destinations
        savefig(fig, path)
        push!(paths, path)
        push!(generated, path)
    end
    return generated
end

end # module Tr4ExportacionFiguras
