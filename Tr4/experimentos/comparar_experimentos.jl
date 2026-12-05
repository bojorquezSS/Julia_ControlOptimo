using TOML, SHA, Dates
# Usa la versión congelada de E2 para evaluar el integrando de ambos escenarios.
include(joinpath(@__DIR__, "J1", "E2_inicio_2016", "codigo", "tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const Q = C.Tr4Configuracion
const P = C.Plots

# Lee resultados numéricos ya guardados sin resolver nuevamente las ecuaciones.
function leer_tabla(path)
    lines = readlines(path)
    header = split(lines[1],',')
    rows = [parse.(Float64,split(s,',')) for s in lines[2:end] if !isempty(s)]
    return (header=header,values=reduce(vcat,permutedims.(rows)))
end

# Recupera controles y estados exclusivamente del periodo común 2024–2040.
function leer_escenario(folder)
    controls = leer_tabla(joinpath(folder,"control_anual.csv")).values
    trajectory = leer_tabla(joinpath(folder,"trayectoria_controlada.csv")).values
    keep = trajectory[:,1] .>= 8.
    return (folder=folder,controls=controls[controls[:,1].>=2024,:],
            t=trajectory[keep,1],x=trajectory[keep,3:11],
            validation=TOML.parsefile(joinpath(folder,"validacion.toml")))
end

# Integra el mismo costo sobre muestras guardadas, fijando el proveedor de cada año.
function costo_comun(scenario,data,cfg)
    n = cfg.muestras_por_año
    length(scenario.t) == 17*n+1 || error("Muestreo común distinto del esperado")
    parts = zeros(6)
    # Recorre los 17 años y usa Simpson independiente con 200 subintervalos por año.
    for i in 1:17
        year = 2023+i
        u = scenario.controls[i,2]
        # Incluye ambos extremos con el proveedor del intervalo que se integra.
        for k in 0:n
            row = (i-1)*n+k+1
            t = year-2016+k/n
            abs(scenario.t[row]-t)<1e-12 || error("No coinciden los tiempos guardados")
            coefficient = (k==0 || k==n) ? 1 : isodd(k) ? 4 : 2
            parts .+= (coefficient/(3*n)) .* C.componentes_costo(t,scenario.x[row,1:8],u,data,cfg;annual_year=year)
        end
    end
    return parts
end

# Crea comparaciones y figuras nuevas sin editar los resultados fuente de E1 o E2.
function comparar(e1folder,e2folder)
    e1,e2 = leer_escenario(e1folder),leer_escenario(e2folder)
    e2input = joinpath(e2folder,"datos_control_f1.toml")
    cfg = C.ConfiguracionControl(año_inicio=2024,instantanea=e2input)
    data = C.cargar_datos(cfg)
    parts1,parts2 = costo_comun(e1,data,cfg),costo_comun(e2,data,cfg)
    names = ["HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion"]
    weights = [cfg.pesos.A_If,cfg.pesos.A_Im,cfg.pesos.A_L,cfg.pesos.A_H,cfg.pesos.A_C]
    indicators1,indicators2 = parts1[1:5]./weights,parts2[1:5]./weights
    stamp = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    root = joinpath(@__DIR__, "J1", "comparacion_E1_E2_2024_2040", "run_"*stamp)
    result,figures = joinpath(root,"resultados"),joinpath(root,"figuras")
    mkpath(result)
    mkpath(figures)
    title = e2.validation["accepted"] ? "E1 y E2: periodo común 2024–2040" : "Comparación diagnóstica: E2 NO aceptado"
    C.guardar_csv(joinpath(result,"controles_comunes.csv"),
        ["year","u_E1","coverage_E1","u_E2","coverage_E2"],
        [(2023+i,e1.controls[i,2],e1.controls[i,3],e2.controls[i,2],e2.controls[i,3]) for i in 1:17])
    C.guardar_csv(joinpath(result,"incidencias_comunes.csv"),
        ["indicator","E1","E2","reduction_percent_vs_E1"],
        [(names[i],indicators1[i],indicators2[i],100*(1-indicators2[i]/indicators1[i])) for i in 1:5])
    C.guardar_csv(joinpath(result,"costos_comunes.csv"),
        ["component","E1","E2"],[(names[i],parts1[i],parts2[i]) for i in 1:6])
    C.guardar_csv(joinpath(result,"estados_inicio_2024.csv"),["state","E1","E2","E2_minus_E1"],
        [(String(name),e1.x[1,i],e2.x[1,i],e2.x[1,i]-e1.x[1,i]) for (i,name) in enumerate(C.Tr4F0F1.COMPARTIMENTOS)])
    endpoints = collect(2024:2041)
    a = P.plot(endpoints,[e1.controls[:,2];e1.controls[end,2]];seriestype=:steppost,
        label="E1",xlabel="Año",ylabel="Tasa efectiva (año⁻¹)",title=title)
    P.plot!(a,endpoints,[e2.controls[:,2];e2.controls[end,2]];seriestype=:steppost,label="E2")
    b = P.plot(endpoints,100 .* [e1.controls[:,3];e1.controls[end,3]];seriestype=:steppost,
        label="E1",xlabel="Año",ylabel="Cobertura nominal (%)")
    P.plot!(b,endpoints,100 .* [e2.controls[:,3];e2.controls[end,3]];seriestype=:steppost,label="E2")
    P.savefig(P.plot(a,b;layout=(2,1),size=(1050,750)),joinpath(figures,"controles_comunes.png"))
    panels = Any[]
    # Superpone los ocho estados desde 2024, conservando la diferencia de sus condiciones iniciales.
    for (i,name) in enumerate(C.Tr4F0F1.COMPARTIMENTOS)
        p = P.plot(2016 .+ e1.t,e1.x[:,i];label="E1",title=String(name),xlabel="Año",ylabel="Estado normalizado")
        P.plot!(p,2016 .+ e2.t,e2.x[:,i];label="E2")
        push!(panels,p)
    end
    P.savefig(P.plot(panels...;layout=(4,2),size=(1150,1200)),joinpath(figures,"estados_comunes.png"))
    P.savefig(P.bar(names[1:5],hcat(indicators1,indicators2);label=["E1" "E2"],bar_position=:dodge,
        ylabel="Incidencia acumulada normalizada",title=title,size=(1050,500)),
        joinpath(figures,"incidencias_comunes.png"))
    P.savefig(P.bar(names,hcat(parts1,parts2);label=["E1" "E2"],bar_position=:dodge,
        ylabel="Contribución al costo 2024–2040",title=title,size=(1050,500)),
        joinpath(figures,"costos_comunes.png"))
    sources = [joinpath(e1folder,n) for n in ("control_anual.csv","trayectoria_controlada.csv","validacion.toml")]
    append!(sources,[joinpath(e2folder,n) for n in ("control_anual.csv","trayectoria_controlada.csv","validacion.toml","datos_control_f1.toml")])
    push!(sources,@__FILE__)
    report = Dict("period"=>"2024–2040; t=[8,25]","E1_source"=>e1folder,"E2_source"=>e2folder,
        "E2_accepted"=>e2.validation["accepted"],"comparison_status"=>title,
        "cost_E1_common"=>sum(parts1),"cost_E2_common"=>sum(parts2),
        "cost_reduction_percent_vs_E1"=>100*(1-sum(parts2)/sum(parts1)),
        "E1_saved_cost_difference"=>abs(sum(parts1)-e1.validation["independent_cost_integral"]),
        "E2_saved_accumulator_increment"=>e2.x[end,9]-e2.x[1,9],
        "E2_quadrature_accumulator_error"=>abs(sum(parts2)-(e2.x[end,9]-e2.x[1,9])),
        "different_2024_states"=>e1.x[1,1:8]!=e2.x[1,1:8],
        "historical_E2_label"=>"2016–2023 contrafactual; no histórico observado",
        "quadrature"=>"Simpson sobre CSV guardados; 200 subintervalos/año; proveedores fijados por intervalo",
        "full_horizon_objectives_compared"=>false,"weights"=>Dict(string(k)=>v for (k,v) in pairs(cfg.pesos)),
        "source_paths"=>sources,"source_sha256"=>[bytes2hex(sha256(read(p))) for p in sources],
        "figures_path"=>figures,"global_optimality_claimed"=>false)
    open(joinpath(root,"manifiesto_comparacion.toml"),"w") do io
        TOML.print(io,report;sorted=true)
    end
    println("Comparación guardada: ",root)
    println("Costo común E1=",sum(parts1),"; E2=",sum(parts2))
    return root
end

# Exige dos ejecuciones explícitas para evitar seleccionar escenarios de manera silenciosa.
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==2 || error("Uso: comparar_experimentos.jl RUTA_RESULTADO_E1 RUTA_RESULTADO_E2")
    comparar(abspath(ARGS[1]),abspath(ARGS[2]))
end

