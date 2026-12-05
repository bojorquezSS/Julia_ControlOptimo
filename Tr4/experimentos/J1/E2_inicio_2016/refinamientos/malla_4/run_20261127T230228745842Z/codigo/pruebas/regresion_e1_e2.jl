using Test, TOML
# Aísla la versión de E1 conservada antes de generalizar el inicio.
module VersionE1
include(joinpath(@__DIR__, "..", "..", "..", "..", "..", "..", "E1_inicio_2024", "codigo", "tr4_control_directo.jl"))
end
include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
const E1 = VersionE1.Tr4ControlDirecto
const E2 = Tr4ControlDirecto
const B1 = E1.Tr4Configuracion
const B2 = E2.Tr4Configuracion
old = B1.ConfiguracionControl(instantanea=joinpath(@__DIR__, "..", "..", "..", "..", "..", "..", "E1_inicio_2024", "configuracion", "datos_control_f1_original.toml"))
new = B2.ConfiguracionControl()
d1,d2 = B1.cargar_datos(old),B2.cargar_datos(new)
@testset "Regresión E1 sin repetir la optimización" begin
    # Compara cada opción existente, exceptuando la ubicación de la instantánea ampliada.
    for key in fieldnames(typeof(old))
        key == :instantanea && continue
        @test getproperty(old,key) == getproperty(new,key)
    end
    @test B1.estado_inicio(d1,old) == B2.estado_inicio(d2,new)
    @test B1.años_control(old) == B2.años_control(new)
    x = B1.estado_inicio(d1,old)
    # Recorre años y puntos interiores para detectar cambios en proveedores, costo o dinámica.
    for year in 2024:2040, fraction in (0.,.25,.75,1.)
        t = year-2016+fraction
        @test B1.tasas_control(t,d1;annual_year=year) == B2.tasas_control(t,d2;annual_year=year)
        @test B1.limite_control(min(t,25.),d1,old) == B2.limite_control(min(t,25.),d2,new)
        # Comprueba vacunación nula y positiva sin cambiar el campo epidemiológico.
        for u in (0.,.01,.1)
            @test E1.dinamica_mayer(t,[x;0.],u,d1,old;annual_year=year) ==
                  E2.dinamica_mayer(t,[x;0.],u,d2,new;annual_year=year)
            @test E1.componentes_costo(t,x,u,d1,old;annual_year=year) ==
                  E2.componentes_costo(t,x,u,d2,new;annual_year=year)
        end
    end
    @test E1.construir_problema(d1,old) !== nothing
    @test E2.construir_problema(d2,new) !== nothing
end
cfg = B2.ConfiguracionControl(año_inicio=2016)
@testset "E2: CI originales, 25 controles y calendario F1" begin
    @test B2.estado_inicio(d2,cfg) == d2.raw["state_2016"]
    @test B2.estado_inicio(d2,cfg) == d2.history.x[1,:]
    @test length(B2.años_control(cfg)) == 25
    @test B2.estado_inicio(d2,cfg) != d2.raw["state_2024"]
    # Revisa cada intervalo histórico, incluidos sus extremos fijados desde la izquierda.
    for year in 2016:2023, fraction in (0.,.5,1.)
        t = year-2016+fraction
        expected = E2.Tr4F0F1.parametros_seleccionados(t,d2.history_provider;annual_year=year)
        @test B2.tasas_control(t,d2;annual_year=year) == expected
        x = B2.estado_inicio(d2,cfg)
        p = B2.parametros_control(d2;annual_year=year)
        @test E2.dinamica_mayer(t,[x;0.],0.,d2,cfg;annual_year=year)[1:8] ==
              E2.Tr4F0F1.F0(t,x,p)
        @test E2.dinamica_mayer(t,[x;0.],.01,d2,cfg;annual_year=year)[1:8] ==
              E2.Tr4F0F1.F0(t,x,p)+.01*E2.Tr4F0F1.F1(x)
    end
    # Verifica un control independiente por año y la elección derecha en fronteras interiores.
    for year in 2016:2040
        @test B2.indice_anual(year-2016,cfg) == year-2015
        @test B2.indice_anual(year-2016+.999,cfg) == year-2015
    end
    @test B2.indice_anual(25.,cfg) == 25
    @test E2.construir_problema(d2,cfg) !== nothing
end
println("Regresión completada sin ejecutar Ipopt.")

