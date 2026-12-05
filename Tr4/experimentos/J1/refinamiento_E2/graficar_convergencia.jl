using TOML, SHA
ENV["GKSwstype"]="100"
using Plots

# Lee tablas de comparación existentes sin recalcular trayectorias ni controles.
function tabla(path)
    lines = readlines(path)
    header = split(lines[1],',')
    rows = [split(line,',') for line in lines[2:end] if !isempty(line)]
    return Dict(name=>[row[i] for row in rows] for (i,name) in enumerate(header))
end

# Genera figuras de convergencia desde resultados ya guardados.
function graficar(root)
    summary = tabla(joinpath(root,"resultados","resumen_mallas.csv"))
    controls = tabla(joinpath(root,"resultados","diferencias_25_tasas.csv"))
    k = parse.(Int,summary["subintervals_per_year"])
    err = parse.(Float64,summary["maximum_state_error"])
    cost_error = abs.(parse.(Float64,summary["mayer_terminal"])-parse.(Float64,summary["independent_quadrature"]))
    figure = plot(k,err;marker=:circle,xscale=:log2,yscale=:log10,xticks=k,
        xlabel="Subintervalos GL3 por año",ylabel="Error máximo en nodos de integración",
        label="Estados frente a reintegración",title="E2: 25 tasas anuales independientes",size=(1000,600))
    hline!(figure,[1e-7];label="Tolerancia original 1e-7",linestyle=:dash)
    savefig(figure,joinpath(root,"figuras","convergencia_estados.png"))
    figure = plot(k,cost_error;marker=:circle,xscale=:log2,yscale=:log10,xticks=k,
        xlabel="Subintervalos GL3 por año",ylabel="|Mayer terminal − cuadratura|",
        label="Error del costo",title="Mismo costo y mismas tolerancias",size=(1000,600))
    savefig(figure,joinpath(root,"figuras","convergencia_costo.png"))
    years = parse.(Int,controls["year"])
    figure = plot(years,parse.(Float64,controls["delta_2_minus_1"]);label="Malla 2 − malla 1",
        marker=:circle,xlabel="Año",ylabel="Diferencia de tasa (año⁻¹)",size=(1050,650))
    plot!(figure,years,parse.(Float64,controls["delta_4_minus_2"]);label="Malla 4 − malla 2",marker=:diamond)
    savefig(figure,joinpath(root,"figuras","diferencias_tasas.png"))
    paths = [joinpath(root,"resultados",name) for name in ("resumen_mallas.csv","diferencias_25_tasas.csv")]
    outputs = sort(readdir(joinpath(root,"figuras");join=true))
    metadata = Dict("script_path"=>@__FILE__,"script_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "input_paths"=>paths,"input_sha256"=>[bytes2hex(sha256(read(p))) for p in paths],
        "output_paths"=>outputs,"output_sha256"=>[bytes2hex(sha256(read(p))) for p in outputs],
        "optimizer_used"=>false,"numeric_inputs_changed"=>false)
    open(joinpath(root,"manifiesto_figuras.toml"),"w") do io
        TOML.print(io,metadata;sorted=true)
    end
    println("Figuras de convergencia: ",joinpath(root,"figuras"))
end

# Recibe una comparación concreta y produce solamente sus gráficas.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Indicar la carpeta de comparación")
    graficar(abspath(ARGS[1]))
end

