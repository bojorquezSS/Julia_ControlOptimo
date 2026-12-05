using Test, TOML
include(joinpath(@__DIR__,"..","..","tr4_control_directo.jl"))
const C = Tr4ControlDirecto

# Comprueba recuperación, condiciones iniciales y datos de las dos curvas sin optimizar.
function comprobar()
    report = Dict{String,Any}("optimizer_used"=>false)
    tests = @testset "Contrafactuales sin vacunación de Tr4" begin
        # Contrasta ambas referencias aceptadas y sus trayectorias almacenadas por separado.
        for id in (:E1,:E2)
            selection = C.seleccionar_experimento(id)
            root = selection.referencia
            validation = TOML.parsefile(joinpath(root,"validacion.toml"))
            config = TOML.parsefile(joinpath(root,"configuracion.toml"))
            cfg = (año_inicio=config["año_inicio"],año_terminal=config["año_terminal"])
            table = C.leer_tabla_figuras(joinpath(root,"trayectoria_controlada.csv")).valores
            optimal = (t=table[:,1],x=table[:,3:11])
            saved = copy(optimal.x)
            counter = C.contrafactual_sin_vacunacion_tr4(optimal,validation,nothing,cfg)
            @test counter.reutilizado
            @test counter.replay.t == optimal.t
            @test counter.replay.x[1,1:8] == optimal.x[1,1:8]
            @test all(iszero,counter.metadata["annual_rates"])
            @test length(counter.metadata["annual_rates"]) == (id == :E1 ? 17 : 25)
            @test all(values(counter.metadata["checks"]))
            @test counter.metadata["optimizer_used"] == false
            if id == :E1
                @test counter.replay.x[1,2] == 0.5291278965731175
                @test all(counter.replay.x[:,2] .> 0.)
            else
                @test all(iszero,counter.replay.x[:,2])
            end
            second = C.contrafactual_sin_vacunacion_tr4(optimal,validation,nothing,cfg)
            @test second.reutilizado
            @test second.manifest == counter.manifest
            @test second.replay.x == counter.replay.x
            p = C.figura_estados_tr4(table[:,2],optimal.x,cfg;sin_vacunacion=counter.replay.x)
            @test length(p.subplots) == 8
            # Verifica ambas curvas, las unidades visuales, los títulos y las leyendas interiores.
            for i in 1:8
                panel = p.subplots[i]
                @test length(panel.series_list) == 2
                @test panel[:title] == C.TITULOS_ESTADOS_TR4[i]
                @test panel[:yaxis][:guide] == ""
                @test panel[:xaxis][:guide] == (i>=7 ? "Year" : "")
                @test panel.series_list[1][:label] == string(C.ESTADOS_FIGURAS_TR4[i])*" optimal"
                @test panel.series_list[2][:label] == string(C.ESTADOS_FIGURAS_TR4[i])*" no vaccination"
                @test panel.series_list[1][:y] == 100000 .* optimal.x[:,i]
                @test panel.series_list[2][:y] == 100000 .* counter.replay.x[:,i]
                @test panel.series_list[1][:linestyle] == :solid
                @test panel.series_list[2][:linestyle] == :dash
                @test panel.series_list[1][:linecolor] == panel.series_list[2][:linecolor]
                @test !startswith(string(panel[:legend_position]),"outer")
            end
            @test optimal.x == saved
            report[string(id)] = Dict("counterfactual_manifest"=>counter.manifest,
                "same_initial_state"=>true,"zero_annual_controls"=>true,
                "cache_recovery_verified"=>true,"checks"=>counter.metadata["checks"],
                "baseline_cost"=>counter.metadata["zero_vaccination_cost"],
                "saved_baseline_cost"=>validation["zero_vaccination_cost"],
                "legend_positions"=>[string(panel[:legend_position]) for panel in p.subplots])
        end
    end
    report["passed"] = true
    report["test_counts"] = string(Test.get_test_counts(tests))
    open(joinpath(@__DIR__,"comprobacion_contrafactuales.toml"),"w") do io
        TOML.print(io,report;sorted=true)
    end
end

comprobar()
