# Configura el backend de exportación antes de cargar la biblioteca de gráficas.
ENV["GKSwstype"] = "100"
using Plots, TOML, SHA, Dates, Printf

# Reutiliza la selección y verificación de procedencia sin evaluar las ecuaciones.
if !isdefined(@__MODULE__, :Tr4F0F1)
    include("f0_f1.jl")
end
if !isdefined(@__MODULE__, :Tr4Configuracion)
    include("configuracion_control.jl")
end

# Centraliza los colores; cada sexo comparte el color de su tipo epidemiológico.
const PALETA_TR4 = (
    susceptible="#4C78A8", vacunado="#7CB342", infectado="#D62728",
    LSIL="#8C1D40", HSIL="#6B4423", CC="#9467BD", limite="#E69F00",
    control="#009BFA"  # Conserva el azul previo de la tasa; solo Sf y Sm cambian a azul apagado.
)
const ESTADOS_FIGURAS_TR4 = (:Sf, :Vf, :If, :L, :H, :Cf, :Sm, :Im)
const COLORES_ESTADOS_TR4 = (
    PALETA_TR4.susceptible, PALETA_TR4.vacunado, PALETA_TR4.infectado,
    PALETA_TR4.LSIL, PALETA_TR4.HSIL, PALETA_TR4.CC,
    PALETA_TR4.susceptible, PALETA_TR4.infectado
)
const TITULOS_ESTADOS_TR4 = (
    "A) Susceptible women", "B) Vaccinated women", "C) Women with HPV",
    "D) Women with LSIL", "E) Women with HSIL", "F) Women with CC",
    "G) Susceptible men", "H) Men with HPV"
)
# Sitúa las leyendas dentro de zonas libres de las curvas aceptadas de cada experimento.
const LEYENDAS_ESTADOS_TR4 = (
    E1=(:topleft, :topright, :topright, :topright, :topright, :bottomright, :bottomright, :topright),
    E2=(:topright, :bottomright, :topright, :topright, :bottomright, :bottomright, :topright, :bottomright)
)
const CLAVES_COSTO_TR4 = ("HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "vacunacion")
const ETIQUETAS_COSTO_TR4 = ("HPV_f", "HPV_m", "LSIL", "HSIL", "CC", "Vaccination")
const COLORES_COSTO_TR4 = (
    PALETA_TR4.infectado, PALETA_TR4.infectado, PALETA_TR4.LSIL,
    PALETA_TR4.HSIL, PALETA_TR4.CC, PALETA_TR4.vacunado
)
const ESTILO_FIGURAS_TR4 = (
    fontfamily="DejaVu Sans", background_color=:white, foreground_color=:black,
    titlefontsize=13, guidefontsize=11, tickfontsize=10, legendfontsize=10,
    linewidth=2.5, gridalpha=0.15, framestyle=:box,
    left_margin=7Plots.mm, right_margin=5Plots.mm,
    top_margin=5Plots.mm, bottom_margin=6Plots.mm
)

# Lee tablas numéricas guardadas sin integrar, interpolar ni modificar sus valores.
function leer_tabla_figuras(path)
    lines = readlines(path)
    columns = split(first(lines), ',')
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end] if !isempty(line)]
    return (columnas=columns, valores=reduce(vcat, permutedims.(rows)))
end

# Verifica las contribuciones del CSV contra el informe aceptado de la misma ejecución.
function leer_costos_figuras(path, validation)
    lines = readlines(path)
    first(lines) == "component,value" || error("Cabecera de contribuciones desconocida")
    values = Dict{String,Float64}()
    # Conserva los seis componentes originales y rechaza entradas duplicadas.
    for line in lines[2:end]
        isempty(line) && continue
        name, value = split(line, ',')
        haskey(values, name) && error("Componente duplicado: " * name)
        values[name] = parse(Float64, value)
    end
    Set(keys(values)) == Set(CLAVES_COSTO_TR4) || error("Se requieren las seis contribuciones originales")
    values == validation["cost_components"] || error("Las contribuciones difieren de la validación aceptada")
    return values
end

# Comprueba los hashes preservados de E1 y la verificación completa de la malla 4 de E2.
function verificar_fuentes_figuras(seleccion, sources)
    Tr4Configuracion.verificar_experimento(seleccion)
    if seleccion.id == :E1
        # Lee el mapa JSON plano de rutas y hashes, sin introducir dependencias nuevas.
        original = read(joinpath(@__DIR__, "experimentos", "proteccion_originales.json"), String)
        hashes = Dict(basename(Base.unescape_string(m.captures[1]))=>m.captures[2]
            for m in eachmatch(r"\"((?:\\.|[^\"\\])*)\"\s*:\s*\"([0-9a-f]{64})\"", original)
            if occursin("run_20261127T191411799Z", Base.unescape_string(m.captures[1])))
        # Contrasta cada entrada con su hash histórico, también para las copias archivadas.
        for path in sources
            get(hashes, basename(path), "") == bytes2hex(sha256(read(path))) ||
                error("Una entrada de E1 difiere del original preservado: " * path)
        end
    end
    return true
end

# Prepara las ocho trayectorias con conversión de escala exclusivamente para la visualización.
function figura_estados_tr4(times, states, cfg)
    ticks = cfg.año_inicio == 2024 ? collect(2024:4:2040) : collect(2016:5:2041)
    legends = cfg.año_inicio == 2024 ? LEYENDAS_ESTADOS_TR4.E1 : LEYENDAS_ESTADOS_TR4.E2
    panels = Plots.Plot[]
    # Conserva el orden de compartimentos y coloca Year únicamente en la última fila.
    for (i, name) in enumerate(ESTADOS_FIGURAS_TR4)
        displayed = 100000 .* states[:,i]  # Crea una copia; los estados guardados permanecen normalizados.
        formatter = maximum(abs.(displayed)) < 100 ? (x -> @sprintf("%.1f",x)) : (x -> @sprintf("%.0f",x))
        push!(panels, Plots.plot(times, displayed; ESTILO_FIGURAS_TR4...,
            color=COLORES_ESTADOS_TR4[i], label=String(name),
            title=TITULOS_ESTADOS_TR4[i], titlelocation=:left,
            xlabel=i >= 7 ? "Year" : "", ylabel="",  # Mantiene la escala numérica por 100,000 sin etiqueta vertical.
            xticks=ticks, xlims=(cfg.año_inicio,cfg.año_terminal), yformatter=formatter,
            legend=legends[i]))
    end
    return Plots.plot(panels...; layout=(4,2), size=(1600,1600), dpi=150)
end

# Representa las tasas y coberturas como escalones anuales sin interpolación lineal.
function figura_control_tr4(U, coverage, upper, cfg)
    endpoints = collect(cfg.año_inicio:cfg.año_terminal)
    ticks = cfg.año_inicio == 2024 ? collect(2024:4:2040) : collect(2016:5:2041)
    a = Plots.plot(endpoints, [U;U[end]]; ESTILO_FIGURAS_TR4...,
        seriestype=:steppost, color=PALETA_TR4.control, label="Optimal u",
        title="A) Effective vaccination rate", titlelocation=:left,
        xlabel="", ylabel="Effective vaccination rate (year⁻¹)", legend=:right,  # Usa el espacio entre ambas tasas.
        xticks=ticks, xlims=(cfg.año_inicio,cfg.año_terminal), ylims=(0.,1.08 * maximum(upper)))
    Plots.plot!(a,endpoints,[upper;upper[end]];seriestype=:steppost,
        color=PALETA_TR4.limite,label="Maximum u",linestyle=:dash,linewidth=2.5)
    b = Plots.plot(endpoints,100 .* [coverage;coverage[end]]; ESTILO_FIGURAS_TR4...,
        seriestype=:steppost,color=PALETA_TR4.vacunado,label="Optimal coverage",
        title="B) Nominal vaccination coverage", titlelocation=:left,
        xlabel="Year",ylabel="Nominal coverage (%)",legend=:topright,  # Las coberturas quedan lejos de esta esquina.
        xticks=ticks,xlims=(cfg.año_inicio,cfg.año_terminal),ylims=(0.,100.))
    return Plots.plot(a,b;layout=(2,1),size=(1400,950),dpi=150)
end

# Añade valores originales y porcentajes del total con precisión para contribuciones pequeñas.
function panel_costos_tr4(indices, values, percentages, title)
    heights = values[indices]
    top = maximum(heights)
    p = Plots.bar(collect(1:length(indices)),heights;ESTILO_FIGURAS_TR4...,
        color=collect(COLORES_COSTO_TR4)[indices],linecolor=:black,linewidth=0.6,
        label=false,title=title,titlefontsize=11,
        ylabel="Contribution to objective function",yscale=:identity,
        ylims=(0.,1.28 * top),xlims=(0.4,length(indices)+0.6),
        xticks=(collect(1:length(indices)),collect(ETIQUETAS_COSTO_TR4)[indices]),
        yformatter=:plain,grid=:y)
    # Identifica cada barra con su valor y su proporción del costo total, también en la ampliación.
    for (position,i) in enumerate(indices)
        label = @sprintf("%.6g\n%.3f%%",values[i],percentages[i])
        Plots.annotate!(p,position,values[i]+0.035 * top,Plots.text(label,10,:black,:bottom,"DejaVu Sans"))
    end
    return p
end

# Conserva las seis barras en escala lineal y amplía las contribuciones menores al cinco por ciento.
function figura_costos_tr4(components)
    values = [components[name] for name in CLAVES_COSTO_TR4]
    total = sum(values)
    total > 0 && all(values .>= 0) || error("Las contribuciones deben ser no negativas y sumar un costo positivo")
    percentages = 100 .* values ./ total
    isapprox(sum(percentages),100.;atol=1e-10,rtol=0.) || error("Porcentajes inconsistentes")
    small = findall(percentages .< 5.)
    allbars = panel_costos_tr4(collect(1:6),values,percentages,"A) All six contributions (linear scale)")
    if isempty(small)
        return Plots.plot(allbars;size=(1400,750),dpi=150,
            plot_title="Exploratory weights: cost contributions",plot_titlefontsize=15)
    end
    detail = panel_costos_tr4(small,values,percentages,"B) Detail: contributions below 5% of total")
    return Plots.plot(allbars,detail;layout=Plots.grid(1,2;widths=[0.58,0.42]),
        size=(1800,800),dpi=150,
        plot_title="Exploratory weights: cost contributions",plot_titlefontsize=15)
end

# Exporta solo imágenes a una carpeta nueva y guarda su manifiesto fuera de figuras.
function graficar_resultados(U,replay,validation,data,cfg,run_name=nothing;
        tasas_guardadas=nothing,fuentes=String[],carpeta_manifiesto=nothing)
    validation["accepted"] || error("Solo se grafican resultados aceptados")
    experimento = cfg.año_inicio == 2024 ? "E1_inicio_2024" :
        cfg.año_inicio == 2016 ? "E2_inicio_2016" : error("Seleccione E1 o E2")
    cfg.año_terminal == 2041 || error("El cierre de los experimentos aceptados es el inicio de 2041")
    length(U) == cfg.año_terminal-cfg.año_inicio || error("Se requiere una tasa por año")
    if tasas_guardadas === nothing
        years = collect(cfg.año_inicio:cfg.año_terminal-1)
        weights = [data.demographic[y-2016+1]["w_f"] for y in years]
        coverage = Tr4Configuracion.tasa_a_cobertura.(U,weights,cfg.T_v)
        upper = Tr4Configuracion.cobertura_a_tasa.(cfg.c_max,weights,cfg.T_v)
    else
        tasas_guardadas[:,1] == collect(cfg.año_inicio:cfg.año_terminal-1) || error("Calendario de controles incorrecto")
        U == tasas_guardadas[:,2] || error("Las tasas difieren de los valores guardados")
        coverage, upper = tasas_guardadas[:,3], tasas_guardadas[:,4]  # Conserva incluso las coberturas guardadas.
    end
    times = 2016 .+ replay.t
    first(times) == cfg.año_inicio && last(times) == cfg.año_terminal || error("Horizonte de trayectoria incorrecto")
    all(diff(times) .> 0) && size(replay.x,1)==length(times) || error("Trayectoria desalineada")
    inputs_before = Dict(path=>bytes2hex(sha256(read(path))) for path in fuentes)
    stamp = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    destination = joinpath(@__DIR__,"figuras",experimento,"run_"*stamp)
    report = carpeta_manifiesto === nothing ?
        joinpath(@__DIR__,"resultados","figuras_"*first(experimento,2)*"_"*stamp) : abspath(carpeta_manifiesto)
    startswith(lowercase(normpath(report))*"\\",lowercase(normpath(joinpath(@__DIR__,"figuras")))*"\\") &&
        error("Los manifiestos deben guardarse fuera de figuras")
    ispath(destination) && error("La carpeta de imágenes ya existe")
    ispath(report) && error("La carpeta del manifiesto ya existe")
    mkpath(destination)
    mkpath(report)
    plots = (
        ("estados_epidemiologicos.png",figura_estados_tr4(times,replay.x,cfg)),
        ("control_anual.png",figura_control_tr4(U,coverage,upper,cfg)),
        ("contribuciones_costo.png",figura_costos_tr4(validation["cost_components"]))
    )
    # Guarda exactamente tres PNG técnicos sin archivos de datos en la carpeta de imágenes.
    for (name,p) in plots
        Plots.savefig(p,joinpath(destination,name))
    end
    inputs_after = Dict(path=>bytes2hex(sha256(read(path))) for path in fuentes)
    inputs_before == inputs_after || error("Una fuente cambió durante la generación")
    values = [validation["cost_components"][name] for name in CLAVES_COSTO_TR4]
    manifest = Dict("experiment"=>experimento,"source_result_id"=>something(run_name,"in_memory"),
        "optimizer_used"=>false,"numerical_integration_used"=>false,"figures_path"=>destination,
        "inputs_sha256"=>inputs_before,"source_accepted"=>true,
        "graphic_code_path"=>@__FILE__,"graphic_code_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "palette"=>Dict(string(k)=>v for (k,v) in pairs(PALETA_TR4)),
        "state_colors"=>Dict(string(k)=>v for (k,v) in zip(ESTADOS_FIGURAS_TR4,COLORES_ESTADOS_TR4)),
        "font_family"=>ESTILO_FIGURAS_TR4.fontfamily,
        "state_scale"=>100000,"state_unit"=>"Individuals per 100,000",
        "state_ylabels"=>fill("",8),
        "state_legend_positions"=>string.(collect(cfg.año_inicio == 2024 ? LEYENDAS_ESTADOS_TR4.E1 : LEYENDAS_ESTADOS_TR4.E2)),
        "control_legend_positions"=>["right","topright"],
        "state_reference"=>"sex-specific reference population","state_titles"=>collect(TITULOS_ESTADOS_TR4),
        "state_xlabels"=>["","","","","","","Year","Year"],"control_xlabels"=>["","Year"],
        "control_style"=>"steppost; annual constants","language"=>"English",
        "cost_values"=>Dict(zip(ETIQUETAS_COSTO_TR4,values)),
        "cost_percentages"=>Dict(zip(ETIQUETAS_COSTO_TR4,100 .* values ./ sum(values))),
        "cost_total"=>sum(values),"cost_scale"=>"linear; detail panel uses the original objective units",
        "images_sha256"=>Dict(name=>bytes2hex(sha256(read(joinpath(destination,name)))) for (name,_) in plots))
    open(joinpath(report,"manifiesto_figuras.toml"),"w") do io
        TOML.print(io,manifest;sorted=true)
    end
    println("Figures: ",destination)
    println("Manifest: ",joinpath(report,"manifiesto_figuras.toml"))
    return destination
end

# Regenera un conjunto únicamente desde los archivos aceptados, sin evaluar el modelo.
function regenerar_figuras(experimento::Symbol;carpeta_manifiesto=nothing)
    seleccion = Tr4Configuracion.seleccionar_experimento(experimento)
    root = seleccion.referencia
    names = ("configuracion.toml","validacion.toml","control_anual.csv",
        "trayectoria_controlada.csv","contribuciones_costo.csv")
    sources = [joinpath(root,name) for name in names]
    verificar_fuentes_figuras(seleccion,sources)
    cfg_raw = TOML.parsefile(sources[1])
    validation = TOML.parsefile(sources[2])
    rates, trajectory = leer_tabla_figuras(sources[3]),leer_tabla_figuras(sources[4])
    rates.columnas == ["year","u","coverage_nominal","u_max","w_f"] || error("Columnas anuales desconocidas")
    trajectory.columnas == ["t","year",String.(ESTADOS_FIGURAS_TR4)...,"z"] || error("Columnas de estados desconocidas")
    trajectory.valores[:,2] == 2016 .+ trajectory.valores[:,1] || error("Calendario de trayectoria inconsistente")
    validation["cost_components"] = leer_costos_figuras(sources[5],validation)
    cfg = (año_inicio=cfg_raw["año_inicio"],año_terminal=cfg_raw["año_terminal"])
    cfg.año_inicio == seleccion.perfil["start_year"] || error("Perfil y horizonte no coinciden")
    expected_controls = seleccion.perfil["annual_controls"]
    size(rates.valores,1) == expected_controls == validation["control_values_count"] || error("Número de controles incorrecto")
    if experimento == :E2
        validation["subintervals_per_year"] == 4 || error("E2 debe utilizar la malla 4 aceptada")
    end
    replay = (t=trajectory.valores[:,1],x=trajectory.valores[:,3:11])
    result = graficar_resultados(rates.valores[:,2],replay,validation,nothing,cfg,root;
        tasas_guardadas=rates.valores,fuentes=sources,carpeta_manifiesto=carpeta_manifiesto)
    verificar_fuentes_figuras(seleccion,sources)
    return result
end

# Selecciona exclusivamente la regeneración gráfica de E1 o E2 desde la consola.
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==1 && only(ARGS) in ("E1","E2") || error("Uso: graficar_control.jl E1|E2")
    regenerar_figuras(Symbol(only(ARGS)))
end

