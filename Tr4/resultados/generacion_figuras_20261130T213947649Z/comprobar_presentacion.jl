using Test, TOML
include(joinpath(@__DIR__,"..","..","graficar_control.jl"))

# Comprueba los datos realmente entregados al graficador y los atributos de presentación.
function comprobar()
    informes = Dict{String,Any}()
    pruebas = @testset "Presentación Tr4 desde resultados guardados" begin
        @test COLORES_ESTADOS_TR4[1] == COLORES_ESTADOS_TR4[7]
        @test COLORES_ESTADOS_TR4[3] == COLORES_ESTADOS_TR4[8]
        @test COLORES_ESTADOS_TR4[2] == COLORES_COSTO_TR4[6]
        @test length(unique(COLORES_ESTADOS_TR4)) == 6
        @test !isdefined(@__MODULE__,:OptimalControl)
        @test !isdefined(@__MODULE__,:OrdinaryDiffEq)
        # Revisa ambas fuentes aceptadas sin ejecutar ecuaciones ni integradores.
        for id in (:E1,:E2)
            seleccion = Tr4Configuracion.seleccionar_experimento(id)
            root = seleccion.referencia
            sources = [joinpath(root,name) for name in ("configuracion.toml","validacion.toml",
                "control_anual.csv","trayectoria_controlada.csv","contribuciones_costo.csv")]
            @test verificar_fuentes_figuras(seleccion,sources)
            config = TOML.parsefile(sources[1])
            validation = TOML.parsefile(sources[2])
            rates = leer_tabla_figuras(sources[3]).valores
            trajectory = leer_tabla_figuras(sources[4]).valores
            costs = leer_costos_figuras(sources[5],validation)
            cfg = (año_inicio=config["año_inicio"],año_terminal=config["año_terminal"])
            states = trajectory[:,3:11]
            before = copy(states)
            p = figura_estados_tr4(trajectory[:,2],states,cfg)
            @test length(p.subplots) == 8
            # Verifica el orden, las ocho leyendas, los títulos y la conversión exclusiva de la vista.
            for i in 1:8
                s = p.subplots[i]
                @test s[:title] == TITULOS_ESTADOS_TR4[i]
                @test s[:xaxis][:guide] == (i >= 7 ? "Year" : "")
                @test s[:yaxis][:guide] == "Individuals per 100,000"
                @test s.series_list[1][:label] == String(ESTADOS_FIGURAS_TR4[i])
                @test s.series_list[1][:y] == 100000 .* states[:,i]
                @test s[:legend_position] == :outertopright
            end
            @test states == before
            @test p.subplots[1].series_list[1][:linecolor] == p.subplots[7].series_list[1][:linecolor]
            @test p.subplots[3].series_list[1][:linecolor] == p.subplots[8].series_list[1][:linecolor]
            q = figura_control_tr4(rates[:,2],rates[:,3],rates[:,4],cfg)
            @test q.subplots[1][:xaxis][:guide] == ""
            @test q.subplots[2][:xaxis][:guide] == "Year"
            @test q.subplots[1][:yaxis][:guide] == "Effective vaccination rate (year⁻¹)"
            @test q.subplots[2][:yaxis][:guide] == "Nominal coverage (%)"
            @test q.subplots[1].series_list[1][:label] == "Optimal u"
            @test q.subplots[1].series_list[2][:label] == "Maximum u"
            @test q.subplots[2].series_list[1][:label] == "Optimal coverage"
            @test q.subplots[1][:legend_position] == :outerright
            @test q.subplots[2][:legend_position] == :outerright
            @test Set(q.subplots[1].series_list[1][:y]) == Set(rates[:,2])
            @test Set(q.subplots[2].series_list[1][:y]) == Set(100 .* rates[:,3])
            values = [costs[name] for name in CLAVES_COSTO_TR4]
            percentages = 100 .* values ./ sum(values)
            @test sum(values) == validation["independent_cost_integral"]
            @test isapprox(sum(percentages),100.;atol=1e-10,rtol=0.)
            @test abs(sum(round.(percentages;digits=3))-100.) <= 0.003
            r = figura_costos_tr4(costs)
            @test length(r.subplots) >= 2
            @test r[:plot_title] == "Exploratory weights: cost contributions"
            @test r.subplots[1][:yaxis][:scale] == :identity
            @test r.subplots[2][:yaxis][:scale] == :identity
            @test r.subplots[1][:yaxis][:guide] == "Contribution to objective function"
            @test length(r.subplots[1][:annotations]) == 6
            informes[string(id)] = Dict("reference"=>root,"annual_controls"=>size(rates,1),
                "cost_total"=>sum(values),"percentage_sum"=>sum(percentages),
                "displayed_percentage_sum"=>sum(round.(percentages;digits=3)),
                "values"=>Dict(zip(ETIQUETAS_COSTO_TR4,values)),
                "percentages"=>Dict(zip(ETIQUETAS_COSTO_TR4,percentages)))
        end
    end
    informes["passed"] = true
    informes["test_counts"] = string(Test.get_test_counts(pruebas))
    informes["optimizer_used"] = false
    informes["integration_used"] = false
    open(joinpath(@__DIR__,"comprobacion_presentacion.toml"),"w") do io
        TOML.print(io,informes;sorted=true)
    end
end

comprobar()
