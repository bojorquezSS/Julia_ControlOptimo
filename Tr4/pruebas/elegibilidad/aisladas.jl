# Construye tasas sintéticas para aislar transporte, vacunación y recuperación sin usar una política real.
function tasas_aisladas(;kwargs...)
    base = (J_d=0.,gamma_f=0.,PL=0.,PH=0.,PrC=0.,r_I=0.,r_L=0.,eV=.93)
    return merge(base,(;kwargs...))
end

@testset "Cohortes: edades y pendientes" begin
    jovenes = [.1,.02,.01,.005,.002,.001]
    banco = K.inicial_uniforme(jovenes,0.;subcohortes_por_edad=4)
    @test length(banco)==20
    @test K.Ef(banco,0.) ≈ .1 atol=1e-15
    @test K.masa_por_edad(banco,0.) ≈ repeat(permutedims(jovenes./5),5,1) atol=1e-15
    M = zeros(6,6)
    # Las cohortes iniciales salen progresivamente; no queda una cola exponencial después de cinco años.
    for year in 1:5
        result = K.evolucionar(banco,0.,Float64(year),M)
        @test K.Ef(result.cohortes,Float64(year)) ≈ .1*(1-year/5) atol=1e-14
        @test sum(sum(s.x) for s in result.salidas20;init=0.)+
            sum(sum(c.x) for c in result.cohortes;init=0.) ≈ sum(jovenes) atol=1e-14
    end
    @test .1exp(-1)>.03 # Ef/5 dejaría una fracción elegible después del cumpleaños 20.
    puntual = [K.ingreso_Asf(.25,.1)]
    before = K.evolucionar(puntual,.25,prevfloat(5.25),M)
    after = K.evolucionar(puntual,.25,5.25,M)
    @test K.Ef(before.cohortes,prevfloat(5.25))==.1
    @test isempty(after.cohortes) && only(after.salidas20).t==5.25
    @test only(after.salidas20).x[1]==.1
    @test puntual[1].x[1]==.1 # El banco original no se modifica durante una prueba.
    @test_throws ArgumentError K.Cohorte(0.,[-.1,0,0,0,0,0])
    @test_throws ArgumentError K.inicial_uniforme(jovenes,0.;subcohortes_por_edad=0)
    @test_throws ArgumentError K.evolucionar(puntual,.25,6.,-ones(6,6))
end

@testset "Uniformidad inicial y aproximación del ingreso continuo" begin
    # Al refinar nodos interiores, el error de la marginal uniforme queda acotado por una subcohorte.
    for n in (1,4,16)
        banco = K.inicial_uniforme([.1,0,0,0,0,0],0.;subcohortes_por_edad=n)
        # Compara tiempos no enteros con la distribución etaria continua sin pérdidas.
        for t in (.13,.63,1.37,3.91,4.99)
            result = K.evolucionar(banco,0.,t,zeros(6,6))
            exact = .1*(1-t/5)
            @test abs(K.Ef(result.cohortes,t)-exact)<=.1/(5n)+1e-14
        end
    end
    a = K.programar_ingresos(t->1+t^2,0.,1.;subintervalos=4)
    b = K.programar_ingresos(t->1+t^2,0.,1.;subintervalos=8)
    error_a = abs(sum(c.x[1] for c in a)-4/3)
    error_b = abs(sum(c.x[1] for c in b)-4/3)
    @test error_b<error_a && error_a/error_b≈4
    entries = K.programar_ingresos(t->.02,0.,1.;subintervalos=4)
    result = K.evolucionar(K.Cohorte[],0.,1.,zeros(6,6);ingresos=entries)
    @test K.Ef(result.cohortes,1.)≈.02 atol=1e-15
    @test all(c->c.x[2:6]==zeros(5),result.cohortes)
    @test K.Ef(result.cohortes,.01)==0. # No aparecen personas antes de su entrada programada.
    @test_throws ArgumentError K.programar_ingresos(t->-.1,0.,1.;subintervalos=4)
end

@testset "Reacciones: vacunación, infección y recuperación por edad" begin
    q = tasas_aisladas()
    M = K.matriz_reacciones(q,0.,.4;perdida_noCC=0.)
    initial = [K.ingreso_Asf(0.,.1)]
    one = K.evolucionar(initial,0.,1.,M)
    two = K.evolucionar(one.cohortes,1.,2.,M)
    @test only(one.cohortes).x[1]≈.1exp(-.4) atol=1e-14
    @test only(one.cohortes).x[2]≈.1*(1-exp(-.4)) atol=1e-14
    @test only(two.cohortes).x[1]≈.1exp(-.8) atol=1e-14
    @test only(two.cohortes).ingreso15==0.
    @test sum(only(two.cohortes).x)≈.1 atol=1e-14
    q = tasas_aisladas(gamma_f=.72)
    M = K.matriz_reacciones(q,0.,0.;perdida_noCC=0.)
    infected = [K.Cohorte(0.,[0,0,.1,0,0,0])]
    recovered = K.evolucionar(infected,0.,1.,M)
    @test K.Ef(recovered.cohortes,1.)≈.1*(1-exp(-.72)) atol=1e-14
    @test only(recovered.cohortes).ingreso15==0.
    M = K.matriz_reacciones(q,2.,0.;perdida_noCC=0.)
    vaccinated = [K.Cohorte(0.,[0,.1,0,0,0,0])]
    breakthrough = K.evolucionar(vaccinated,0.,1.,M)
    @test only(breakthrough.cohortes).x[3]>0
    @test K.Ef(breakthrough.cohortes,1.)>0
    @test sum(only(breakthrough.cohortes).x)≈.1 atol=1e-14
    @test only(breakthrough.cohortes).ingreso15==0.
    q = tasas_aisladas(r_I=.32,r_L=.22)
    M = K.matriz_reacciones(q,0.,0.;perdida_noCC=0.)
    lesions = K.evolucionar([K.Cohorte(0.,[0,0,0,0,.1,0])],0.,1.,M)
    @test only(lesions.cohortes).x[4]>0 && only(lesions.cohortes).x[3]>0
    @test only(lesions.cohortes).x[1]==0. # Las regresiones no se inventan como retornos directos a Sf.
    q = tasas_aisladas(J_d=.13)
    M = K.matriz_reacciones(q,0.,0.;perdida_noCC=.001)
    mortality = K.evolucionar([K.Cohorte(0.,[.1,0,0,0,0,.01])],0.,1.,M)
    @test only(mortality.cohortes).x[1]≈.1exp(-.001) atol=1e-14
    @test only(mortality.cohortes).x[6]≈.01exp(-.13) atol=1e-14
    @test minimum(only(mortality.cohortes).x)>=0
    @test K.validar_subconjuntos([.2,.1,.1,.1,.1,.1,1.,0.],[.1,.01,0,0,0,0])
    @test !K.validar_subconjuntos([.2,.1,.1,.1,.1,.1,1.,0.],[.21,0,0,0,0,0])
end
