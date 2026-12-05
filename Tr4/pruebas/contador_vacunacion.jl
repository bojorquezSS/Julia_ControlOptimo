using Test
include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
const C = Tr4ControlDirecto

@testset "Cuadratura del flujo u Sf" begin
    t = collect(range(8.,9.;length=201))
    # Un polinomio cúbico comprueba integración anual exacta y evita usar el estado final.
    sf = 0.2 .+ 0.1 .* (t.-8.).^3
    q = C.integral_anual_vacunacion_tr4(0.3,t,sf)
    @test q ≈ 0.3*(0.2+0.1/4) atol=1e-15 rtol=0.
    @test abs(q-0.3last(sf)) > 0.01
    @test C.integral_anual_vacunacion_tr4(0.,t,fill(0.8,length(t))) == 0.
    @test C.flujo_vacunacion_tr4(0.3,0.2) ≈ 0.06
    @test_throws ErrorException C.integral_anual_vacunacion_tr4(0.3,t[1:end-1],sf[1:end-1])
    @test_throws ErrorException C.integral_anual_vacunacion_tr4(0.3,2 .* t,sf)
    @test_throws ErrorException C.integral_anual_vacunacion_tr4(-0.3,t,sf)
    @test_throws ErrorException C.integral_anual_vacunacion_tr4(NaN,t,sf)
    cfg = C.ConfiguracionControl()
    exact = 0.7*(exp(-0.2*8)-exp(-0.2*9))/0.2
    @test C.integral_adaptativa_contador_tr4(t->0.7exp(-0.2t),8.,9.,cfg) ≈ exact atol=1e-12 rtol=1e-10
end

@testset "Fronteras anuales y referencias aceptadas" begin
    # Comprueba ambos perfiles sin optimizar y detecta una mezcla de controles al cerrar el año.
    for id in (:E1,:E2)
        selection = C.seleccionar_experimento(id)
        @test C.verificar_experimento(selection)
        cfg = C.configuracion_perfil(selection.perfil,
            joinpath(selection.raiz,"configuracion","datos_control_f1_original.toml"))
        U = collect(1.:(cfg.año_terminal-cfg.año_inicio)) ./ 100
        @test length(U) == (id==:E1 ? 17 : 25)
        # El extremo derecho usa el nuevo control en el selector global y el anterior en su cuadratura.
        for (i,year) in enumerate(C.años_control(cfg))
            a,b = year-2016.,year-2015.
            @test C.control_anual(a,U,cfg) == U[i]
            @test C.control_anual(prevfloat(b),U,cfg) == U[i]
            @test C.control_anual(b,U,cfg) == U[min(i+1,length(U))]
            t = collect(range(a,b;length=201))
            @test C.integral_anual_vacunacion_tr4(U[i],t,ones(length(t))) ≈ U[i] atol=1e-15 rtol=0.
        end
    end
end
