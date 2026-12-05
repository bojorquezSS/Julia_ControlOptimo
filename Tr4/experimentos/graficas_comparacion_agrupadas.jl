using TOML, SHA
ENV["GKSwstype"]="100"
using Plots

# Lee nombres y dos columnas de comparación ya calculadas y conservadas.
function leer_comparacion(path)
    rows = [split(line,',') for line in readlines(path)[2:end] if !isempty(line)]
    return (names=[r[1] for r in rows], a=[parse(Float64,r[2]) for r in rows], b=[parse(Float64,r[3]) for r in rows])
end

# Desplaza las barras explícitamente para que el backend GR muestre ambos escenarios sin ocultarlos.
function dibujar_barras(data,ylabel,destination)
    x = collect(1:length(data.names))
    p = bar(x .- .18,data.a;bar_width=.34,label="E1",xticks=(x,data.names),
        ylabel=ylabel,title="2024–2040: comparación diagnóstica; E2 NO aceptado",size=(1100,550))
    bar!(p,x .+ .18,data.b;bar_width=.34,label="Candidato E2")
    savefig(p,destination)
end

# Genera únicamente figuras adicionales; conserva las tablas y las figuras anteriores.
function generar(root)
    files = ["incidencias_comunes.csv","costos_comunes.csv"]
    outputs = ["incidencias_comunes_agrupadas.png","costos_comunes_agrupados.png"]
    labels = ["Incidencia acumulada normalizada","Contribución al costo común"]
    # Dibuja incidencias y costos con los mismos valores ya guardados por el análisis.
    for (input,output,label) in zip(files,outputs,labels)
        dibujar_barras(leer_comparacion(joinpath(root,"resultados",input)),label,joinpath(root,"figuras",output))
    end
    metadata = Dict("script_path"=>@__FILE__,"script_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "input_paths"=>[joinpath(root,"resultados",name) for name in files],
        "output_paths"=>[joinpath(root,"figuras",name) for name in outputs],
        "numeric_data_changed"=>false)
    metadata["input_sha256"] = [bytes2hex(sha256(read(p))) for p in metadata["input_paths"]]
    metadata["output_sha256"] = [bytes2hex(sha256(read(p))) for p in metadata["output_paths"]]
    open(joinpath(root,"manifiesto_figuras_agrupadas.toml"),"w") do io
        TOML.print(io,metadata;sorted=true)
    end
    println("Figuras agrupadas guardadas: ",joinpath(root,"figuras"))
end

# Recibe el análisis guardado que se desea representar; no resuelve ODE ni NLP.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Indicar la carpeta de comparación")
    generar(abspath(ARGS[1]))
end

