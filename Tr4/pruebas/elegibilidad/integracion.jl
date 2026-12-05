include(joinpath(@__DIR__,"..","..","tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const F = A.Tr4F0F1
using OrdinaryDiffEq

@testset "Integración local con epidemiología original y J1 intacta" begin
    # Comprueba ambos calendarios aceptados sin construir ni resolver problemas de optimización.
    for id in (:E1,:E2)
        selection = C.seleccionar_experimento(id)
        @test C.verificar_experimento(selection)
        cfg = C.configuracion_perfil(selection.perfil,joinpath(selection.raiz,"configuracion","datos_control_f1_original.toml"))
        data = C.cargar_datos(cfg)
        t0 = cfg.año_inicio-2016.
        year = cfg.año_inicio
        q = C.tasas_control(t0,data;annual_year=year)
        p = F.ParametrosTr4(q;modo_demografico=:constant_population_differentiated)
        x = C.estado_inicio(data,cfg)
        w = data.demographic[year-2016+1]["w_f"]
        y = w .* x[1:6] # Hipótesis sintética explícita de independencia edad-estado; no CI aprobada E3/E4.
        df = data.demographic[year-2016+1]["J_df"]
        # Recupera el componente de mortalidad sin confundirlo con el egreso total J_df.
        mu = MORTALIDADES[year]
        kf = .25C.limite_control(t0,data,cfg)
        d = A.derivadas_candidatas(t0,x,y,kf,p;mortalidad_noCC=mu)
        original = F.F0(t0,x,p)
        @test sum(d.dx[1:6])≈0. atol=1e-14
        @test sum(d.dx[7:8])≈0. atol=1e-14
        @test d.dx[1]-original[1]≈-kf*y[1] atol=1e-15
        @test d.dx[2]-original[2]≈kf*y[1] atol=1e-15
        @test d.dx[3:8]==original[3:8]
        @test d.Asf==q.J_df*(sum(x[1:6])-x[6])+q.J_d*x[6]
        @test d.dy[1]-(K.matriz_reacciones(q,q.beta_f*x[8]/sum(x[7:8]),kf;perdida_noCC=mu)*y)[1]≈d.Asf atol=1e-15
        @test K.validar_subconjuntos(x,y)
        zero_y = copy(y); zero_y[1]=0.
        @test A.derivadas_candidatas(t0,x,zero_y,kf,p;mortalidad_noCC=mu).q_vac==0.
        @test C.componentes_costo(t0,x,kf,data,cfg;annual_year=year)[6]≈3*.25^2 atol=1e-14
        @test cfg.pesos==(A_If=10.,A_Im=10.,B=6.,A_L=3.,A_H=3.,A_C=1.)
        # Durante menos de un año, la frontera a los 20 procede de la densidad inicial uniforme y satisface B'=M*B.
        rhs = function (state,_,t)
            rates = C.tasas_control(t,data;annual_year=year)
            params = F.ParametrosTr4(rates;modo_demografico=:constant_population_differentiated)
            z = A.derivadas_candidatas(t,state[1:8],state[9:14],kf,params;
                mortalidad_noCC=mu,salida20=state[15:20])
            lambda_f = rates.beta_f*state[8]/sum(state[7:8])
            M = K.matriz_reacciones(rates,lambda_f,kf;perdida_noCC=mu)
            return vcat(z.dx,z.dy,M*state[15:20])
        end
        # B(t0)=Y(t0)/5 se usa solo para esta prueba uniforme; no se restablece durante la evolución.
        sol = solve(ODEProblem(rhs,vcat(x,y,y./5),(t0,t0+.1)),Vern9(lazy=false);
            reltol=cfg.rtol_integracion,abstol=cfg.atol_integracion,saveat=range(t0,t0+.1;length=21))
        @test occursin("Success",string(sol.retcode))
        # Comprueba positividad, población y subconjuntos durante el intervalo sintético, no solo al cierre.
        for state in sol.u
            @test minimum(state)>=-cfg.tolerancia_no_negatividad
            @test sum(state[1:6])≈1. atol=cfg.tolerancia_poblacion
            @test sum(state[7:8])≈1. atol=cfg.tolerancia_poblacion
            @test K.validar_subconjuntos(state[1:8],state[9:14];atol=cfg.tolerancia_no_negatividad)
        end
        @test sol.u[end][15:20]!=sol.u[end][9:14]./5 # Las entradas Asf impiden volver a imponer uniformidad.
        @test df>mu
        @test C.limite_control(t0,data,cfg)==C.cobertura_a_tasa(cfg.c_max,w,cfg.T_v)
    end
end

@testset "Decisión demográfica pendiente detectada" begin
    q = (A_f=0.,A_m=0.,J_df=.021,J_dm=.02,J_d=.13,PL=0.,PH=0.,PrC=0.,
        gamma_f=.72,gamma_m=1.36,r_I=0.,r_L=0.,eV=.93,beta_f=0.,beta_m=0.,k_f=0.)
    p = F.ParametrosTr4(q;modo_demografico=:constant_population_differentiated)
    x = [.1,.9,0.,0.,0.,0.,1.,0.]
    y = [.1,.05,0.,0.,0.,0.] # Estado admisible: todas las susceptibles actuales son jóvenes, otras mujeres son mayores.
    @test K.validar_subconjuntos(x,y)
    diagnostic = A.diagnosticar_frontera(0.,x,y,0.,p;mortalidad_noCC=.001)
    @test diagnostic.decision_pendiente
    @test !diagnostic.cierre_global_certificado
    @test !diagnostic.frontera_local_admisible
    @test 1 in diagnostic.indices_en_riesgo
    @test diagnostic.derivada_margen[1]≈-.002 atol=1e-15
    @test sum(A.derivadas_candidatas(0.,x,y,0.,p;mortalidad_noCC=.001).dx[1:6])≈0. atol=1e-15
end
