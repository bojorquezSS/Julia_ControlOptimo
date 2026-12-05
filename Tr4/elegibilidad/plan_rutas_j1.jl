module Tr4PlanRutasJ1

using TOML, SHA
export planificar_rutas

# Devuelve un plan verificable de rutas sin crear directorios, copiar ni mover archivos.
function planificar_rutas(raiz=normpath(joinpath(@__DIR__,"..")))
    mappings = Dict{String,Any}[]
    # Mantiene las fuentes históricas vigentes y describe solamente sus destinos futuros J1.
    for tipo in ("experimentos","figuras"), id in ("E1_inicio_2024","E2_inicio_2016","E3_inicio_2024","E4_inicio_2016")
        source = joinpath(raiz,tipo,id)
        destination = joinpath(raiz,tipo,"J1",id)
        historical = startswith(id,"E1") || startswith(id,"E2")
        paths = historical && isdir(source) ? sort([joinpath(d,f) for (d,_,fs) in walkdir(source) for f in fs]) : String[]
        push!(mappings,Dict("type"=>tipo,"experiment"=>id,"historical"=>historical,
            "current_path"=>historical ? source : "not_created",
            "planned_path"=>destination,"source_exists"=>isdir(source),
            "destination_exists"=>ispath(destination),"files_count"=>length(paths),
            "source_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in paths)))
    end
    return Dict("executed"=>false,"moves_performed"=>0,"copies_performed"=>0,
        "scientific_family"=>"J1","mappings"=>mappings,
        "reserved_only"=>[joinpath(raiz,"experimentos","J2"),joinpath(raiz,"figuras","J2")],
        "absolute_path_policy"=>"Conservar manifiestos históricos; resolver rutas antiguas mediante un mapa externo antes de mover. Verificar hashes tras una futura migración.",
        "current_selector_modified"=>false,
        "accepted_e2"=>"E2_inicio_2016/refinamientos/malla_4/run_20261127T230228745842Z/resultados")
end

end
