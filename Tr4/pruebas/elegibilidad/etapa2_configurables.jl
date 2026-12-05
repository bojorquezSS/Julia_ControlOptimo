using Test,TOML,SHA
include(joinpath(@__DIR__,"..","..","elegibilidad","edades_completas.jl"))
const D=Tr4EdadesCompletas
const K=D.K

# Aísla los cumpleaños y la vacunación mediante parámetros sintéticos sin otros flujos.
function tasas_transporte(;kwargs...)
    base=(A_f=0.,A_m=0.,J_df=0.,J_dm=0.,J_d=0.,PL=0.,PH=0.,PrC=0.,
        gamma_f=0.,gamma_m=0.,r_I=0.,r_L=0.,eV=.93,beta_f=0.,beta_m=0.,k_f=0.)
    return merge(base,(;kwargs...))
end

# Ejecuta pruebas dinámicas de selecciones alternativas sin modificar las configuraciones E3/E4.
function comprobar(report)
    path=joinpath(report,"validacion_edades_configurables.toml")
    ispath(path) && error("El informe ya existe")
    error_max=0.
    summary=@testset "Selecciones de edad y CC50" begin
        q=tasas_transporte()
        # Cambia la selección, no las ecuaciones; la entrada en elegibilidad ocurre al cumplir la edad correspondiente.
        for (entry,edades) in ((-4.75,20:24),(-9.75,vcat(collect(15:19),collect(25:29))))
            cfg=K.ConfiguracionEdades(edades_elegibles=edades,kf_max=.5)
            r=D.simular_diagnostico([K.ingreso_Asf(entry,.1)],0.,[1.,0.],0.,.5,q,cfg;
                mu=0.,Of=0.,kf=t->.4,subpasos_por_ano=8)
            @test first(r.filas).Ef==0.
            @test any(f->f.t==.25 && f.Ef≈.1,r.filas)
            @test r.estado[1]≈.1exp(-.1) atol=1e-10
            @test r.estado[2]≈.1*(1-exp(-.1)) atol=1e-10
            @test sum(r.estado[1:6])≈.1 atol=1e-10
            error_max=max(error_max,abs(r.estado[1]-.1exp(-.1)))
        end
        joven=K.ConfiguracionEdades(edades_elegibles=15:19,kf_max=.5)
        salir=D.simular_diagnostico([K.ingreso_Asf(-4.75,.1)],0.,[1.,0.],0.,.5,q,joven;
            mu=0.,Of=0.,kf=t->.4,subpasos_por_ano=8)
        @test first(salir.filas).Ef>0.
        @test all(f->f.Ef==0.,filter(f->f.t>=.25,salir.filas))
        @test salir.estado[1]>0. # La susceptible pendiente permanece en Sf después de cumplir 20.
        qc=tasas_transporte(J_d=.13)
        cc=D.simular_diagnostico([K.Cohorte(-34.75,[0,0,0,0,0,.1])],0.,[1.,0.],0.,.5,qc,joven;
            mu=0.,Of=0.,kf=t->0.,subpasos_por_ano=8)
        @test cc.cc50≈.1exp(-.13*.5) atol=1e-10
        @test cc.estado[6]≈cc.cc50 atol=1e-10
        @test sum(cc.salidas50)==0. # CC no se elimina por cumplir 50.
        @test sum(cc.estado[1:6])≈.1 atol=1e-10
        @test cc.estado[1]>0. # Solo Asf reemplaza la mortalidad de CC; no hay otra entrada.
        error_max=max(error_max,abs(cc.cc50-.1exp(-.13*.5)))
        qin=tasas_transporte(J_df=.02)
        otro=K.ConfiguracionEdades(edades_elegibles=20:24,kf_max=.5)
        nacimiento=D.simular_diagnostico([K.ingreso_Asf(-15.,.1)],0.,[1.,0.],0.,.25,qin,otro;
            mu=0.,Of=.02,kf=t->.4,subpasos_por_ano=8)
        @test all(f->f.Ef==0.,nacimiento.filas) # Asf ingresa a 15, no directamente al intervalo elegido.
        @test last(nacimiento.filas).vacunaciones==0.
        @test nacimiento.estado[1]>.1
    end
    data=Dict("tests_passed"=>true,"test_summary"=>sprint(show,Test.get_test_counts(summary)),
        "max_error_analytic_reference"=>error_max,"optimizer_called"=>false,
        "source_sha256"=>Dict((@__FILE__)=>bytes2hex(sha256(read(@__FILE__)))),
        "cases"=>["20–24","15–19 y 25–29","salida a los 20","CC50 retenido","Asf solo a 15"])
    open(path,"w") do io
        TOML.print(io,data;sorted=true)
    end
    println(data)
end

# Solo ejecuta casos sintéticos y escribe un informe nuevo en la carpeta de etapa 2.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Uso: etapa2_configurables.jl carpeta_informe")
    comprobar(abspath(only(ARGS)))
end
