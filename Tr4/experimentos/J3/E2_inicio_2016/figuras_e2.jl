# Genera archivos científicos sin abrir ventanas; todas las conversiones se limitan a la presentación.
ENV["GKSwstype"] = "100"
using Plots

# Importa directamente la exportacion comun, sin heredar el exportador de J3-E1.
include(joinpath(@__DIR__, "..", "..", "..", "src", "salida", "figuras.jl"))
using .Tr4ExportacionFiguras: guardar_figura


# Muestrea estados y contadores con la convención derecha en cada frontera anual.
function serie_figura(replay)
    calendar = collect(range(2016.0, 2041.0; length=5001))
    values = zeros(length(calendar), 16)
    # Evalúa el terminal usando el último segmento, sin crear un año adicional de intervención.
    for (i, year) in enumerate(calendar)
        t = year - 2016
        j = min(floor(Int, t) + 1, 25)
        values[i, :] .= replay.segmentos[j](t)
    end
    return (calendar=calendar, values=values)
end

# Guarda seis figuras PNG/PDF en la carpeta exclusiva de esta ejecución de J3-E2.
function generar_figuras(policies, U, data, stamp)
    folder = joinpath(RAIZ_FIGURAS, "run_" * stamp)
    ispath(folder) && error("No se sobrescriben figuras")
    mkpath(folder)
    paths, panels = String[], []
    series = [serie_figura(p.replay) for p in policies]
    colors = [:gray45, :royalblue, :darkorange, :purple, :darkgreen]
    styles = [:solid, :solid, :solid, :dash, :solid]
    names = [p.label for p in policies]
    default(fontfamily="sans-serif", linewidth=2, guidefontsize=9, tickfontsize=8,
        legendfontsize=8, titlefontsize=11, background_color=:white,
        left_margin=16Plots.mm, right_margin=4Plots.mm, bottom_margin=5Plots.mm, top_margin=4Plots.mm)
    titles = ["Susceptible females", "Vaccinated females", "HPV-infected females", "LSIL", "HSIL", "CC", "Susceptible males", "HPV-infected males"]
    # Expresa cada estado por cien mil habitantes de referencia del sexo correspondiente.
    for j in 1:8
        ylabel = j <= 6 ? "Per 100,000 reference females" : "Per 100,000 reference males"
        panel = plot(title=titles[j], xlabel="Year", ylabel=ylabel, xlims=(2016, 2041), legend=j == 1 ? :best : false)
        # La curva J2 se conserva aunque coincida prácticamente con J3.
        for i in eachindex(policies)
            plot!(panel, series[i].calendar, 1e5 .* series[i].values[:, j]; color=colors[i],
                linestyle=styles[i], label=names[i], linewidth=i == 5 ? 2.5 : 1.5)
        end
        push!(panels, panel)
    end
    guardar_figura(plot(panels...; layout=(4, 2), size=(1300, 1400)), folder, "epidemiological_states", paths)
    years, refs = collect(2016:2041), [referencia_anual(year, data).k_ref for year in ANIOS]
    oldU = controles_j2()
    rates = (1 .+ U) .* refs
    c1 = plot(years, vcat(oldU, oldU[end]); seriestype=:steppost, color=:purple, linestyle=:dash,
        label="J2 (infeasible)", title="Annual relative control", xlabel="Year", ylabel="Relative control")
    plot!(c1, years, vcat(U, U[end]); seriestype=:steppost, color=:darkgreen, label="J3 optimized")
    hline!(c1, [0.0]; color=:royalblue, linestyle=:dash, label="Reference: u_f = 0")
    c2 = plot(years, vcat(refs, refs[end]); seriestype=:steppost, color=:royalblue,
        label="Reference rate", title="Applied vaccination rate", xlabel="Year", ylabel="Rate (1/year)")
    plot!(c2, years, vcat(rates, rates[end]); seriestype=:steppost, color=:darkgreen, label="J3 optimized rate")
    guardar_figura(plot(c1, c2; layout=(2, 1), size=(1100, 800)), folder, "optimal_control_and_vaccination_rate", paths)
    costs = reduce(vcat, [permutedims(vcat(collect(PESOS) .* p.replay.final[9:13], p.replay.final[15])) for p in policies])
    short = ["No new vaccination", "Reference", "Double rate (infeasible)", "J2 (infeasible)", "J3 optimized"]
    p1 = plot(xticks=(1:5, short), ylabel="Integrated weighted cost", title="Epidemiological cost contributions", legend=:outerright,
        ylims=(0.0, 1.08maximum(sum(costs[:, 1:5]; dims=2))))
    lower = zeros(5)
    labels = ["HPV females", "HPV males", "LSIL", "HSIL", "CC"]
    # Apila explícitamente las contribuciones para mantener compatibilidad con GR.
    for j in 1:5
        upper = lower + costs[:, j]
        bar!(p1, collect(1:5), upper; fillrange=lower, bar_width=0.65, label=labels[j])
        lower = upper
    end
    p2 = bar(short, costs[:, 6]; color=colors, label="Control penalty", ylabel="Integrated cost",
        title="Control penalty and objective", ylims=(0.0, 1.1maximum(p.replay.final[16] for p in policies)))
    scatter!(p2, short, [p.replay.final[16] for p in policies]; color=:black, marker=:diamond, label="Total objective")
    guardar_figura(plot(p1, p2; layout=(2, 1), size=(1300, 850)), folder, "cost_contributions", paths)
    ref_events = policies[2].replay.final[9:13]
    reduction = reduce(hcat, [100 .* (1 .- policies[i].replay.final[9:13] ./ ref_events) for i in (1, 3, 4, 5)])
    p1 = bar(short, [p.replay.final[16] for p in policies]; color=colors, label=false, ylabel="Objective",
        title="Comparison of fixed, J2 and J3 policies", ylims=(0.0, 1.1maximum(p.replay.final[16] for p in policies)))
    p2 = plot(xticks=(1:5, labels), ylabel="Event reduction vs reference (%)", title="Accumulated epidemiological events",
        legend=:outerright, ylims=(1.08minimum(reduction), 1.15maximum(reduction)))
    # Desplaza las barras; no modifica el valor de los eventos ni la función objetivo.
    for (j, i) in enumerate((1, 3, 4, 5))
        bar!(p2, collect(1:5) .+ (j - 2.5) * 0.19, reduction[:, j]; bar_width=0.18, color=colors[i], label=names[i])
    end
    hline!(p2, [0.0]; color=:black, linewidth=1, label=false)
    guardar_figura(plot(p1, p2; layout=(2, 1), size=(1300, 850)), folder, "policy_comparison", paths)
    p1 = plot(xlabel="Year", ylabel="Per 100,000 reference females", title="Cumulative new vaccination events", legend=:bottomright)
    p2 = plot(xlabel="Year", ylabel="Per 100,000 reference females", title="Annual new vaccination events", legend=:topright)
    # El contador global comienza en cero en 2016 para cada política.
    for i in eachindex(policies)
        plot!(p1, series[i].calendar, 1e5 .* series[i].values[:, 14]; color=colors[i], linestyle=styles[i], label=names[i])
        annual = [1e5 * (s.u[end][14] - s.u[1][14]) for s in policies[i].replay.segmentos]
        plot!(p2, collect(ANIOS), annual; color=colors[i], linestyle=styles[i], label=names[i], marker=:circle, markersize=2)
    end
    guardar_figura(plot(p1, p2; layout=(2, 1), size=(1200, 850)), folder, "cumulative_vaccinations", paths)
    q = [s.u[end][14] - s.u[1][14] for s in policies[end].replay.segmentos]
    capacities = [capacidad_anual(year, data) for year in ANIOS]
    p = bar(collect(ANIOS), 1e5 .* q; color=:darkgreen, label="J3 annual vaccinations", xlabel="Year",
        ylabel="Per 100,000 reference females", title="Annual vaccinations versus annual capacity", legend=:topright,
        ylims=(0.0, 1.12e5maximum(capacities)), size=(1150, 650))
    plot!(p, collect(ANIOS), 1e5 .* capacities; color=:black, marker=:diamond, label="Annual capacity")
    oldq = [s.u[end][14] - s.u[1][14] for s in policies[4].replay.segmentos]
    plot!(p, collect(ANIOS), 1e5 .* oldq; color=:purple, linestyle=:dash, label="J2 annual vaccinations")
    # Marca los años activos en la misma escala que vacunaciones y capacidades.
    active = findall(abs.(capacities - q) .<= TOL_CAPACIDAD)
    if !isempty(active)
        scatter!(p, collect(ANIOS)[active], 1e5 .* q[active]; color=:red, marker=:star5,
            markersize=9, label="Active capacity")
    end
    ylims!(p, (0.0, 1.12e5 * maximum(vcat(capacities, oldq))))
    guardar_figura(p, folder, "annual_vaccinations_vs_capacity", paths)
    return paths
end
