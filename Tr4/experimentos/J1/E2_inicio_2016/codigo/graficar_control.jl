# Configura el backend de exportación antes de cargar la biblioteca de gráficas.
ENV["GKSwstype"] = "100"
using Plots

# Genera figuras de datos ya validados sin abrir ventanas ni alterar resultados históricos.
function graficar_resultados(U,replay,validation,data,cfg,run_name)
    destination = joinpath(@__DIR__,"figuras",run_name)
    mkpath(destination)
    years = collect(años_control(cfg))
    weights = [data.demographic[y-2016+1]["w_f"] for y in years] # Pesos poblacionales por año.
    coverage = tasa_a_cobertura.(U,weights,cfg.T_v)
    upper = cobertura_a_tasa.(cfg.c_max,weights,cfg.T_v)
    endpoints = collect(cfg.año_inicio:cfg.año_terminal)
    a = Plots.plot(endpoints,[U;U[end]];seriestype=:steppost,label="u óptimo",
        xlabel="Año",ylabel="Tasa efectiva (año⁻¹)")
    Plots.plot!(a,endpoints,[upper;upper[end]];seriestype=:steppost,label="u máximo",linestyle=:dash)
    b = Plots.plot(endpoints,100 .* [coverage;coverage[end]];seriestype=:steppost,
        label="Cobertura nominal",xlabel="Año",ylabel="Cobertura (%)")
    Plots.savefig(Plots.plot(a,b;layout=(2,1),size=(950,700)),joinpath(destination,"control_anual.png"))
    times = 2016 .+ replay.t
    panels = Any[]
    # Recorre los ocho compartimentos conservando su orden y su escala normalizada.
    for (i,name) in enumerate(COMPARTIMENTOS)
        push!(panels,Plots.plot(times,replay.x[:,i];label=String(name),xlabel="Año",
            ylabel="Cantidad normalizada",title=String(name)))
    end
    Plots.savefig(Plots.plot(panels...;layout=(4,2),size=(1100,1100)),
                  joinpath(destination,"estados_epidemiologicos.png"))
    names = ["HPV_f","HPV_m","LSIL","HSIL","CC","vacunacion"]
    values = [validation["cost_components"][n] for n in names] # Prioridades efectivas, no supuestas.
    Plots.savefig(Plots.bar(names,values;label=false,ylabel="Contribución al costo",
        title="Pesos exploratorios: contribuciones verificadas",size=(950,450)),
        joinpath(destination,"contribuciones_costo.png"))
    return destination
end

