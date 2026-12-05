# Importa funciones originales sin ejecutar los lanzadores ni las auditorías de otras etapas.
function reutilizar_funciones(destino::Module, path, nombres)
    pendientes = Set(Symbol.(nombres))
    # Recorre únicamente los bloques superiores y los módulos; conserva cada función sin transformarla.
    function visitar(nodo)
        nodo isa Expr || return
        if nodo.head == :function
            firma = nodo.args[1]
            nombre = firma isa Expr && firma.head == :call ? firma.args[1] : nothing
            if nombre in pendientes
                Core.eval(destino, nodo)
                delete!(pendientes, nombre)
            end
        elseif nodo.head in (:toplevel, :block, :module)
            # No visita cuerpos de funciones ajenas ni ejecuta instrucciones del archivo fuente.
            for hijo in nodo.args
                visitar(hijo)
            end
        end
    end
    visitar(Meta.parseall(read(path, String); filename=path))
    isempty(pendientes) || error("Faltan funciones reutilizables en $path: $pendientes")
    return nothing
end
