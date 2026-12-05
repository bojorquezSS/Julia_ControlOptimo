# Usa el backend científico instalado sin abrir ventanas gráficas.
ENV["GKSwstype"] = "100"
using Plots

# Importa la exportacion comun sin depender del codigo de otro experimento.
include(joinpath(@__DIR__, "..", "..", "..", "src", "salida", "figuras.jl"))
using .Tr4ExportacionFiguras: guardar_figura

# Muestrea las soluciones densas con convención derecha en las fronteras anuales.
function serie_para_figura(replay)
    calendar = collect(range(2016.0, 2041.0; length=5001))
    values = zeros(length(calendar), 16)
    # Mantiene el último proveedor al evaluar el inicio terminal de 2041.
    for (i, year) in enumerate(calendar)
        t = year - 2016
        segment = min(floor(Int, t) + 1, 25)
        values[i, :] .= replay.segmentos[segment](t)
    end
    return (calendar=calendar, values=values)
end

# Genera las cinco figuras solicitadas con etiquetas y leyendas en inglés.
function generar_figuras(policies, U, data, stamp)
    folder = joinpath(RAIZ_FIGURAS, "run_" * stamp)
    ispath(folder) && error("No se sobrescriben figuras")
    mkpath(folder)
    paths = String[]
    series = [serie_para_figura(p.replay) for p in policies]
    colors = [:gray45, :royalblue, :darkorange, :darkgreen]
    names = [p.label for p in policies]
    default(fontfamily="sans-serif", linewidth=2, guidefontsize=10, tickfontsize=8,
        legendfontsize=8, titlefontsize=11, background_color=:white,
        left_margin=10Plots.mm, right_margin=4Plots.mm, bottom_margin=5Plots.mm, top_margin=4Plots.mm)
    titles = ["Susceptible females", "Vaccinated females", "HPV-infected females", "LSIL",
        "HSIL", "CC", "Susceptible males", "HPV-infected males"]
    panels = []
    # Compara los ocho estados originales sobre las mismas escalas temporales.
    for j in 1:8
        panel = plot(title=titles[j], xlabel="Year", ylabel="Normalized population",
            xlims=(2016, 2041), legend=j == 1 ? :best : false)
        # Conserva la identificación de políticas en todos los paneles.
        for i in eachindex(policies)
            plot!(panel, series[i].calendar, series[i].values[:, j]; color=colors[i],
                label=names[i], linewidth=i == 4 ? 2.5 : 1.5)
        end
        push!(panels, panel)
    end
    guardar_figura(plot(panels...; layout=(4, 2), size=(1250, 1300)), folder, "epidemiological_states", paths)

    refs = [FIJOS.referencia_anual(year, data).k_ref for year in FIJOS.ANIOS]
    rates = (1 .+ U) .* refs
    equiv = [-expm1(-rates[i]) / FIJOS.referencia_anual(year, data).w for (i, year) in enumerate(FIJOS.ANIOS)]
    years = collect(2016:2041)
    p1 = plot(years, vcat(U, U[end]); seriestype=:steppost, color=:darkgreen,
        label="Optimized u_f", ylabel="Relative control", xlabel="Year", title="Annual relative control", legend=:topright)
    hline!(p1, [0.0]; color=:royalblue, linestyle=:dash, label="Reference: u_f = 0")
    p2 = plot(years, vcat(refs, refs[end]); seriestype=:steppost, color=:royalblue,
        label="Reference rate", ylabel="Rate (1/year)", xlabel="Year", title="Applied vaccination rate")
    plot!(p2, years, vcat(rates, rates[end]); seriestype=:steppost, color=:darkgreen, label="Optimized applied rate")
    p3 = plot(years, 100 .* vcat(equiv, equiv[end]); seriestype=:steppost, color=:darkgreen,
        label="Nominal equivalent", ylabel="Nominal equivalent (%)", xlabel="Year", title="Rate-derived indicator; no coverage cap")
    plot!(p3, years, 100 .* vcat([FIJOS.referencia_anual(year, data).c_nominal for year in FIJOS.ANIOS], FIJOS.referencia_anual(2040, data).c_nominal); seriestype=:steppost, color=:royalblue, linestyle=:dash, label="Nominal reference")
    guardar_figura(plot(p1, p2, p3; layout=(3, 1), size=(1100, 1000)), folder, "optimal_control_and_vaccination_rate", paths)

    costs = reduce(vcat, [permutedims(vcat(collect(FIJOS.PESOS) .* p.replay.final[9:13], p.replay.final[15])) for p in policies])
    short_names = ["No new vaccination", "Reference", "Double rate", "Optimized"]
    c1 = plot(xticks=(1:4, short_names), title="Epidemiological cost contributions",
        ylabel="Integrated weighted cost", legend=:outerright,
        ylims=(0.0, 1.08maximum(sum(costs[:, 1:5]; dims=2))))
    lower = zeros(4)
    cost_labels = ["HPV females", "HPV males", "LSIL", "HSIL", "CC"]
    # Dibuja las barras apiladas explícitamente; GR no implementa bar_position.
    for j in 1:5
        upper = lower + costs[:, j]
        bar!(c1, collect(1:4), upper; fillrange=lower, bar_width=0.65, label=cost_labels[j])
        lower = upper
    end
    c2 = bar(short_names, costs[:, 6]; color=colors, label="Control penalty",
        title="Control penalty and total J2", ylabel="Integrated cost",
        ylims=(0.0, 1.1maximum(p.replay.final[16] for p in policies)))
    scatter!(c2, short_names, [p.replay.final[16] for p in policies]; color=:black, marker=:diamond, label="Total J2")
    guardar_figura(plot(c1, c2; layout=(2, 1), size=(1250, 850)), folder, "cost_contributions", paths)

    reference = policies[2].replay.final[9:13]
    reduction = reduce(hcat, [100 .* (1 .- p.replay.final[9:13] ./ reference) for p in policies[[1, 3, 4]]])
    q1 = bar(short_names, [p.replay.final[16] for p in policies]; color=colors, label=false,
        ylabel="J2", title="Comparison of fixed and optimized policies",
        ylims=(0.0, 1.1maximum(p.replay.final[16] for p in policies)))
    q2 = plot(xticks=(1:5, ["HPV females", "HPV males", "LSIL", "HSIL", "CC"]),
        ylabel="Event reduction vs reference (%)", title="Accumulated epidemiological events", legend=:outerright,
        ylims=(1.08minimum(reduction), 1.15maximum(reduction)))
    # Desplaza cada política de forma explícita para obtener barras agrupadas en GR.
    for (j, policy_index) in enumerate((1, 3, 4))
        bar!(q2, collect(1:5) .+ (j - 2) * 0.24, reduction[:, j]; bar_width=0.22,
            color=colors[policy_index], label=names[policy_index])
    end
    hline!(q2, [0.0]; color=:black, label=false, linewidth=1)
    guardar_figura(plot(q1, q2; layout=(2, 1), size=(1250, 850)), folder, "policy_comparison", paths)

    v1 = plot(xlabel="Year", ylabel="Vaccinations per 100,000 reference females",
        title="Cumulative new vaccination events", legend=:bottomright)
    v2 = plot(xlabel="Year", ylabel="Annual events per 100,000 reference females",
        title="Annual new vaccination events", legend=:topright)
    # Los contadores empiezan en cero en 2016; no incluyen las vacunadas iniciales.
    for i in eachindex(policies)
        plot!(v1, series[i].calendar, 100000 .* series[i].values[:, 14]; color=colors[i], label=names[i])
        annual = [100000 * (sol.u[end][14] - sol.u[1][14]) for sol in policies[i].replay.segmentos]
        plot!(v2, collect(2016:2040), annual; color=colors[i], label=names[i], marker=:circle, markersize=3)
    end
    guardar_figura(plot(v1, v2; layout=(2, 1), size=(1200, 850)), folder, "cumulative_vaccinations", paths)
    return paths
end
