using Test,TOML,SHA
include("runtests.jl") # Reutiliza auxiliares de la etapa 1 sin ejecutar su punto de entrada.
include(joinpath(@__DIR__,"..","..","elegibilidad","edades_completas.jl"))
const D=Tr4EdadesCompletas
const K2=D.K

# Construye parámetros sintéticos declarados; no modifica ninguna calibración ni configuración aceptada.
function parametros_etapa2(;mu=.001,Of=.02,kwargs...)
    base=(A_f=0.,A_m=0.,J_df=mu+Of,J_dm=.02,J_d=.13,PL=.3,PH=.1,PrC=.05,
        gamma_f=.72,gamma_m=1.36,r_I=.32,r_L=.22,eV=.93,beta_f=.04,beta_m=.2,k_f=0.)
    return merge(base,(;kwargs...))
end

# Ejecuta regresiones anteriores y nuevas pruebas de edades, límites y balance sin optimizar.
function ejecutar_etapa2(baseline)
    report=dirname(baseline);before=TOML.parsefile(baseline)["files"]
    output=joinpath(report,"validacion_etapa2.toml")
    ispath(output) && error("El informe ya existe")
    medidas=Dict{String,Any}()
    pruebas=@testset "Etapa 2: edades completas J1" begin
        include("aisladas.jl")
        include("integracion.jl")
        @testset "Configuraciones independientes y edades seleccionables" begin
            cfg=K2.ConfiguracionEdades()
            @test cfg.c_max==1 && cfg.kf_max===nothing
            @test K2.tasa_cobertura(.7)≈1.2039728043259361
            @test K2.tasa_cobertura(.99)≈4.605170185988091
            @test_throws DomainError K2.tasa_cobertura(1.)
            @test_throws ArgumentError K2.ConfiguracionEdades(kf_max=Inf)
            @test_throws ArgumentError K2.ConfiguracionEdades(edades_elegibles=14:19)
            @test K2.configuracion_experimento(:E3).controles==17
            @test K2.configuracion_experimento(:E4).controles==25
            @test !K2.configuracion_experimento(:E4).listo_para_optimizar
            @test K2.pendientes_quinquenios(Dict(15=>5666681,45=>3757511))==[20,25,30,35,40]
            c=K2.ingreso_Asf(.25,.1)
            joven=K2.ConfiguracionEdades(edades_elegibles=15:19)
            mayor=K2.ConfiguracionEdades(edades_elegibles=20:24)
            mixto=K2.ConfiguracionEdades(edades_elegibles=vcat(collect(15:19),collect(25:29)))
            @test K2.elegible(c,.25,joven) && !K2.elegible(c,5.25,joven)
            @test !K2.elegible(c,.25,mayor) && K2.elegible(c,5.25,mayor)
            @test !K2.elegible(c,.25-1e-4,joven)
            @test !K2.elegible(c,5.25,mixto) && K2.elegible(c,10.25,mixto)
        end
        @testset "Inicialización completa y CC mayor de 49" begin
            x=[.6,.3,.04,.03,.02,.01];poblaciones=[10.,12.,14.,16.,18.,20.,22.] # Datos sintéticos desiguales.
            ini=K2.inicializar_completo(x,poblaciones,0.;subcohortes_por_edad=2,cc50_inicial=.002)
            @test length(ini.cohortes)==70
            @test K2.agregado_completo(ini.cohortes,ini.cc50,[.9,.1])[1:6]≈x atol=1e-14
            # Verifica los siete grupos sin imponer que cada uno tenga un séptimo de la población.
            for g in 1:7
                masa=sum(sum(c.x) for c in ini.cohortes if 5(g-1)<=-c.ingreso15<5g)
                @test masa≈(sum(x)-.002)*poblaciones[g]/sum(poblaciones) atol=1e-14
            end
            @test_throws ArgumentError K2.inicializar_completo(x,poblaciones[1:2],0.;subcohortes_por_edad=1,cc50_inicial=0.)
            c=K2.Cohorte(-34.75,[.1,.02,.03,.01,.005,.004]) # Cumple 50 a t=.25.
            @test length(D.retirar_50([c],.002,prevfloat(.25)-1e-12).cohortes)==1
            fin=D.retirar_50([c],.002,.25)
            @test isempty(fin.cohortes)
            @test fin.salida50==c.x[1:5]
            @test fin.cc50≈.006
            @test sum(fin.salida50)+fin.cc50≈sum(c.x)+.002 atol=1e-15
        end
        @testset "Simulaciones fijas y discrepancia demográfica" begin
            q=parametros_etapa2();mu=.001;Of=.02
            cfg=K2.ConfiguracionEdades(kf_max=.5)
            x=[.6,.3,.04,.03,.02,.01]
            errores=Float64[];defectos=Float64[];resultados=Any[]
            # Refina el transporte y las fechas de entrada; no recorta ni renormaliza ningún estado.
            for n in (1,2,4)
                ini=K2.inicializar_completo(x,[10.,12.,14.,16.,18.,20.,22.],0.;subcohortes_por_edad=n,cc50_inicial=0.)
                r=D.simular_diagnostico(ini.cohortes,ini.cc50,[.9,.1],0.,1.,q,cfg;
                    mu=mu,Of=Of,kf=t->.2,subpasos_por_ano=4n)
                push!(resultados,r);push!(errores,r.error_balance);push!(defectos,last(r.filas).defecto_clausura)
                @test r.minimo>=-1e-10
                @test r.error_balance<1e-9
                @test all(f->0<=f.Ef<=f.Sf+1e-10,r.filas)
                @test all(f->abs(f.Nf-1-f.defecto_clausura)<1e-9,r.filas)
                @test sum(r.estado[7:8])≈1. atol=1e-9
                @test r.cc50>0
                @test !r.formulacion_definitiva && !r.optimizer_used
            end
            @test maximum(abs.(defectos))>1e-5 # Defecto científico visible: no se declara erróneamente Nf constante.
            # Comprueba convergencia de una observable sobre dos refinamientos consecutivos.
            differences=[abs(resultados[i].estado[1]-resultados[i+1].estado[1]) for i in 1:2]
            @test differences[2]<differences[1]
            medidas["max_error_identidad_balance"]=maximum(errores)
            medidas["defectos_Nf_por_malla"]=defectos
            medidas["diferencias_Sf_entre_mallas"]=differences
            medidas["minimo_estado"]=minimum(r.minimo for r in resultados)
            # Exporta los flujos reales y el egreso agregado original para que su diferencia pueda revisarse.
            open(joinpath(report,"balance_poblacional.csv"),"w") do io
                println(io,join(string.(keys(first(last(resultados).filas))),","))
                # Escribe cada tiempo conservando todas las cifras utilizadas en la comprobación.
                for row in last(resultados).filas
                    println(io,join(values(row),","))
                end
            end
            vacio=K2.ConfiguracionEdades(edades_elegibles=Int[],kf_max=.5)
            ini=K2.inicializar_completo(x,[10.,12.,14.,16.,18.,20.,22.],0.;subcohortes_por_edad=1,cc50_inicial=0.)
            sin=D.simular_diagnostico(ini.cohortes,0.,[.9,.1],0.,.25,q,vacio;mu=mu,Of=Of,kf=t->.2,subpasos_por_ano=4)
            @test last(sin.filas).vacunaciones==0.
            @test all(f->f.Ef==0.,sin.filas)
            # Una cohorte que no cumple 50 y un Of nulo permiten comprobar conservación exacta del candidato.
            compatible=parametros_etapa2(mu=0.,Of=0.,J_d=0.,beta_f=0.,beta_m=0.,PL=0.,PH=0.,PrC=0.,gamma_f=0.,r_I=0.,r_L=0.)
            c=[K2.ingreso_Asf(0.,1.)]
            conservar=D.simular_diagnostico(c,0.,[1.,0.],0.,1.,compatible,cfg;mu=0.,Of=0.,kf=t->.2,subpasos_por_ano=4)
            @test sum(conservar.estado[1:6])≈1. atol=1e-10
            @test conservar.estado[1]≈exp(-.2) atol=1e-10
            @test conservar.estado[2]≈1-exp(-.2) atol=1e-10
            @test conservar.conserva_Nf_original
            @test conservar.error_balance<1e-10
        end
        @testset "Preservación de originales y etapa 1" begin
            modificado=normpath(joinpath(TR4,"elegibilidad","cohortes.jl"))
            # Solo el módulo común de cohortes recibe una inclusión; el resto de los archivos previos se conserva.
            for (path,hash) in before
                if normpath(path)==modificado
                    @test bytes2hex(sha256(read(joinpath(report,"cohortes_etapa1.jl"))))==hash
                else
                    @test bytes2hex(sha256(read(path)))==hash
                end
            end
        end
    end
    validation=Dict("test_summary"=>sprint(show,Test.get_test_counts(pruebas)),"tests_passed"=>true,
        "measurements"=>medidas,"population_closure_approved"=>false,"optimization_performed"=>false,
        "family"=>"J1","eligible_ages_default"=>collect(15:19),"theoretical_c_max"=>1.,
        "finite_kf_max_default"=>"not_decided","original_optimizer_bounds_modified"=>false,
        "annual_accumulated_constraint_added"=>false,"age_domain"=>[15,49],
        "missing_conapo_quinquennia"=>[20,25,30,35,40],"initial_CC50"=>"explicit hypothesis required",
        "rtol"=>1e-11,"atol"=>1e-13,"original_files_checked"=>length(before))
    open(output,"w") do io
        TOML.print(io,validation;sorted=true)
    end
    paths=[joinpath(TR4,"elegibilidad",n) for n in ("cohortes.jl","extension_edades.jl","edades_completas.jl","formulacion_etapa2.txt")]
    push!(paths,@__FILE__)
    metadata=Dict("source_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in paths),
        "preservation_snapshot"=>baseline,"allowed_extension"=>joinpath(TR4,"elegibilidad","cohortes.jl"),
        "optimizer_called"=>false,"historical_experiments_moved"=>false,
        "outputs_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in (output,joinpath(report,"balance_poblacional.csv"))))
    open(joinpath(report,"manifiesto_etapa2.toml"),"w") do io
        TOML.print(io,metadata;sorted=true)
    end
    println("RESULTADOS: ",report)
    println(medidas)
end

# Ejecuta pruebas y diagnósticos; no construye problemas de optimización E3/E4.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Uso: etapa2.jl huellas_previas.toml")
    ejecutar_etapa2(abspath(only(ARGS)))
end
