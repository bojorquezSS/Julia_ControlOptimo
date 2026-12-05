using Test, ForwardDiff, SHA, TOML
include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
using .Tr4ControlDirecto
using .Tr4ControlDirecto.Tr4Configuracion
using .Tr4ControlDirecto.Tr4F0F1

# Verifica la formulación y las conversiones sin invocar ningún optimizador.
function probar_control()
    cfg = ConfiguracionControl()
    data = cargar_datos(cfg)
    x8 = data.raw["state_2024"]
    @testset "Tr4 Mayer: datos, dinámica y control anual" begin
        @test estado_inicio(data,cfg) == x8
        @test data.history.x[end,:] == x8
        @test data.history.t[end] == 8.
        @test length(años_control(cfg)) == 17
        @test cfg.año_inicio == 2024 && cfg.año_terminal == 2041
        @test verificar_fuentes(data)
        @test cfg.pesos == (A_If=10.,A_Im=10.,B=6.,A_L=3.,A_H=3.,A_C=1.)
        @test data.raw["mC"] == 3.8224568549774696e-5
        @test data.raw["mCAs"] == 8.54092544305432e-5
        # Compara cada derivada futura contra el oráculo del archivo equations.py de Python.
        for case in data.raw["python_checks"]
            t,u = case["t"],case["u"]
            actual = tr4_rhs_controlado(t,x8,parametros_control(data),u)
            @test all(isapprox.(actual,case["expected"];rtol=1e-12,atol=1e-14))
            @test abs(sum(actual[1:6])) <= 1e-13
            @test abs(sum(actual[7:8])) <= 1e-13
        end
        U = zeros(17)
        # Verifica la equivalencia de límites y coberturas y la constancia de cada intervalo.
        for (i,year) in enumerate(años_control(cfg))
            t = year-2016.
            w = data.demographic[year-2016+1]["w_f"]
            upper = limite_control(t,data,cfg)
            @test isapprox(tasa_a_cobertura(upper,w,cfg.T_v),cfg.c_max;rtol=1e-14)
            @test cobertura_a_tasa(0.,w,cfg.T_v) == 0.
            @test tasa_a_cobertura(0.,w,cfg.T_v) == 0.
            U[i] = .25*upper
            @test isapprox(componentes_costo(t,x8,U[i],data,cfg)[6],(cfg.pesos.B/2)*.25^2;rtol=1e-14)
            q = tasas_control(t+.5,data)
            @test q.beta_f == data.frozen.beta_f && q.beta_m == data.frozen.beta_m
            @test q.PL == data.frozen.PL && q.PH == data.frozen.PH && q.PrC == data.frozen.PrC
        end
        # Recorre puntos interiores de cada año para rechazar interpolaciones lineales del control.
        for (i,year) in enumerate(años_control(cfg))
            t = year-2016.
            @test control_anual(t,U,cfg) == U[i]
            @test control_anual(t+.25,U,cfg) == U[i]
            @test control_anual(t+.999999,U,cfg) == U[i]
        end
        @test control_anual(25.,U,cfg) == U[end]
        q2040 = tasas_control(24.5,data)
        @test q2040.J_df == tasas_control(25.,data).J_df
        y0 = vcat(x8,0.)
        dy = dinamica_mayer(8.,y0,U[1],data,cfg)
        @test length(dy) == 9
        @test dy[1:8] == tr4_rhs_controlado(8.,x8,parametros_control(data),U[1])
        @test dy[9] == sum(componentes_costo(8.,x8,U[1],data,cfg))
        @testset "Diferenciación del estado Mayer" begin
            jac = ForwardDiff.jacobian(y -> dinamica_mayer(8.5,y,U[1],data,cfg),y0)
            @test all(isfinite,jac)
            @test all(jac[:,9] .== 0) # z no retroalimenta la epidemiología ni el costo instantáneo.
        end
        susceptible = [1.,0,0,0,0,0,1.,0]
        @test all(componentes_costo(8.,susceptible,0.,data,cfg) .== 0)
        init = Tr4ControlDirecto.construir_inicializacion(U,data,cfg)
        @test init.state(0)[1:8] == x8 # Sondeo interno de dimensión; no es una evaluación del modelo en 2016.
        @test init.control(0) == U[1]
        problem = construir_problema(data,cfg)
        @test Tr4ControlDirecto.OptimalControl.state_dimension(problem) == 9
        @test Tr4ControlDirecto.OptimalControl.control_dimension(problem) == 1
        @test Tr4ControlDirecto.OptimalControl.has_mayer_cost(problem)
        @test !Tr4ControlDirecto.OptimalControl.has_lagrange_cost(problem)
        replay = reintegrar(U,data,cfg)
        parts = Tr4ControlDirecto.cuadratura_independiente(U,replay,data,cfg)
        @test replay.x[1,1:8] == x8 && replay.x[1,9] == 0.
        @test maximum(abs.(sum(replay.x[:,1:6];dims=2).-1)) <= cfg.tolerancia_poblacion
        @test maximum(abs.(sum(replay.x[:,7:8];dims=2).-1)) <= cfg.tolerancia_poblacion
        @test minimum(replay.x[:,1:8]) >= -cfg.tolerancia_no_negatividad
        @test isapprox(replay.x[end,9],sum(parts);rtol=1e-8,atol=1e-9)
        @test verificar_fuentes(data)
    end
end

probar_control()

