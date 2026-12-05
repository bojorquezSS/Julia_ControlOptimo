using Test,TOML,SHA
include(joinpath(@__DIR__,"..","..","elegibilidad","datos_quinquenios.jl"))
include(joinpath(@__DIR__,"..","..","elegibilidad","edades_completas.jl"))
const B=Tr4DatosQuinquenales
const D=Tr4EdadesCompletas
const TR4=normpath(joinpath(@__DIR__,"..",".."))

# Ejecuta pruebas de lectura, inicialización y balance usando las tablas nuevas sin optimizar.
function comprobar(folder,python)
    report=joinpath(folder,"validacion_julia.toml")
    ispath(report) && error("No se sobrescriben informes")
    d=B.leer_tablas(joinpath(folder,"tablas_quinquenales.toml"))
    raw=TOML.parsefile(joinpath(TR4,"pruebas","datos_control_f1.toml"))
    medidas=Dict{String,Any}()
    summary=@testset "Datos quinquenales: puente y demografía" begin
        @test B.validar_tablas(d)
        @test length(d["filas"])==350 && length(d["totales"])==50
        @test B.poblaciones(d,2016)[1]==5666681
        @test sum(B.poblaciones(d,2016))==33866746
        @test sum(B.poblaciones(d,2016,"masculino"))==32395433
        @test B.poblaciones(d,2040)[7]==5190193
        @test_throws ArgumentError B.poblaciones(d,2015)
        @test_throws ArgumentError B.poblaciones(d,2016,"ambos")
        malo=deepcopy(d);malo["filas"][2]=deepcopy(malo["filas"][1])
        @test_throws ErrorException B.validar_tablas(malo)
        malo=deepcopy(d);malo["filas"][1]["poblacion"]=-1
        @test_throws ErrorException B.validar_tablas(malo)
        malo=deepcopy(d);malo["filas"][1]["poblacion"]=1.5
        @test_throws ErrorException B.validar_tablas(malo)
        malo=deepcopy(d);malo["totales"][1]["poblacion"]+=1
        @test_throws ErrorException B.validar_tablas(malo)
        malo=deepcopy(d);malo["fuentes_sha256"][first(keys(malo["fuentes_sha256"]))]="0"^64
        @test_throws ErrorException B.validar_tablas(malo)
        # Verifica mortalidad bruta y dos ajustes candidatos, sin aplicarlos como nuevos parámetros.
        for y in 2016:2040,sexo in ("femenino","masculino")
            P=B.poblaciones(d,y,sexo);m=B.mortalidades_brutas(d,y,sexo)
            t=only(r for r in d["totales"] if r["anio"]==y && r["sexo"]==sexo)
            @test sum(P.*m)/sum(P)≈t["defunciones"]/t["poblacion"] atol=1e-16
            @test minimum(m)>=0
        end
        # Ambos ajustes preservan la media original solo con los pesos poblacionales de referencia.
        for y in 2016:2040
            c=B.candidatos_mortalidad(d,y);P=B.poblaciones(d,y)
            @test sum(P.*c.resta_uniforme)/sum(P)≈c.media_original_sin_CC atol=1e-16
            @test sum(P.*c.reescala_proporcional)/sum(P)≈c.media_original_sin_CC atol=1e-16
            @test c.requiere_decision
        end
        # Comprueba las inicializaciones genéricas de 2016 y 2024; la segunda no sustituye la reconstrucción histórica E3.
        for (y,x) in ((2016,raw["state_2016"]),(2024,raw["state_2024"]))
            ini=B.inicializar(d,y,x[1:6],y-2016.;subcohortes_por_edad=2,cc50_inicial=0.)
            @test B.K.agregado_completo(ini.cohortes,ini.cc50,x[7:8])≈x atol=1e-14
            @test length(ini.cohortes)==70
            P=B.poblaciones(d,y)
            # La selección admite un quinquenio o combinaciones, independientemente de la inicialización.
            for edades in (15:19,20:24,vcat(collect(15:19),collect(25:29)))
                cfg=B.K.ConfiguracionEdades(edades_elegibles=edades)
                E=sum(c.x[1] for c in ini.cohortes if B.K.elegible(c,y-2016.,cfg))
                indices=edades==15:19 ? [1] : edades==20:24 ? [2] : [1,3]
                @test E≈x[1]*sum(P[indices])/sum(P) atol=1e-14
                @test 0<=E<=x[1]
            end
        end
        P=B.poblaciones(d,2016);c=B.candidatos_mortalidad(d,2016)
        x=raw["state_2016"];Bg=P./sum(P).*(1-x[6]);Of=P[7]/(5sum(P))
        F50=Of*sum(Bg)
        balanced=B.balance_por_edad(d,2016,Bg,x[6],F50;mu_por_grupo=c.resta_uniforme,J_d=raw["demography"][1]["J_d"])
        @test abs(balanced.dNf)<1e-15
        desiguales=zeros(7);desiguales[7]=1.
        distinto=B.balance_por_edad(d,2016,desiguales,0.,Of;mu_por_grupo=c.resta_uniforme,J_d=.13)
        @test abs(distinto.diferencia_edad)<1e-15 && abs(distinto.diferencia_mortalidad)>1e-4
        medidas["defecto_mortalidad_con_todo_B_en_45_49"]=distinto.diferencia_mortalidad
        medidas["mortalidad_bruta_f_2016"]=c.bruta
        medidas["mu_original_2016"]=c.media_original_sin_CC
        medidas["error_balance_inicial_independencia"]=abs(balanced.dNf)
        # Un diagnóstico con poblaciones reales y parámetros F1 congelados mantiene la mortalidad uniforme original.
        q=merge((A_f=0.,A_m=0.,J_df=raw["demography"][1]["J_df"],J_dm=raw["demography"][1]["J_dm"],
            J_d=raw["demography"][1]["J_d"],beta_f=raw["theta"]["beta_f1"],beta_m=raw["theta"]["beta_m1"],
            PL=raw["theta"]["PL1"],PH=raw["theta"]["PH1"],PrC=raw["theta"]["PrC1"],k_f=0.),
            (;(Symbol(k)=>raw["conditioning"][k] for k in ("gamma_f","gamma_m","r_I","r_L","eV"))...))
        kmax=-log1p(-.99P[1]/sum(P));cfg=D.K.ConfiguracionEdades(kf_max=kmax)
        resultados=Any[]
        # Refina cohortes y entradas; no adopta las tasas etarias candidatas ni calcula una política óptima.
        for n in (1,2,4)
            ini=B.inicializar(d,2016,x[1:6],0.;subcohortes_por_edad=n,cc50_inicial=0.)
            r=D.simular_diagnostico(ini.cohortes,0.,x[7:8],0.,1.,q,cfg;mu=c.media_original_sin_CC,
                Of=Of,kf=t->.25kmax,subpasos_por_ano=4n)
            @test r.error_balance<1e-9 && r.minimo>=-1e-10
            @test all(f->0<=f.Ef<=f.Sf+1e-10,r.filas)
            push!(resultados,r)
        end
        medidas["defectos_Nf_diagnostico_F1_congelado"]=[last(r.filas).defecto_clausura for r in resultados]
        medidas["max_error_identidad_balance"]=maximum(r.error_balance for r in resultados)
        medidas["resoluciones_por_edad"]=[1,2,4]
        medidas["tasas_etarias_adoptadas"]=false
        open(joinpath(folder,"diagnostico_balance.csv"),"w") do io
            println(io,join(string.(keys(first(last(resultados).filas))),","))
            # Guarda la resolución más fina con precisión completa.
            for row in last(resultados).filas
                println(io,join(values(row),","))
            end
        end
        # Una segunda exportación debe producir exactamente los mismos bytes TOML.
        exporter=joinpath(TR4,"elegibilidad","exportar_quinquenios.py")
        run(`$python -B $exporter $(joinpath(folder,"reproduccion"))`)
        @test read(joinpath(folder,"tablas_quinquenales.toml"))==read(joinpath(folder,"reproduccion","tablas_quinquenales.toml"))
        before=TOML.parsefile(joinpath(folder,"huellas_previas.toml"))["files"]
        # Ningún archivo anterior, incluidas ambas tablas Python y todos los históricos, puede cambiar.
        for (p,h) in before
            @test bytes2hex(sha256(read(p)))==h
        end
    end
    validation=Dict("tests_passed"=>true,"test_summary"=>sprint(show,Test.get_test_counts(summary)),
        "measurements"=>medidas,"scientific_closure_adopted"=>false,"optimizer_used"=>false,
        "initial_independence_is_hypothesis"=>true,"initial_CC50_for_diagnostic"=>0.,
        "diagnostic_policy"=>"0.25*original_kmax_2016; fixed parameters F1 at 2016; one year only",
        "rtol"=>1e-11,"atol"=>1e-13,"data_export_sha256"=>bytes2hex(sha256(read(joinpath(folder,"tablas_quinquenales.toml")))))
    open(report,"w") do io
        TOML.print(io,validation;sorted=true)
    end
    sources=[joinpath(TR4,"elegibilidad",n) for n in ("datos_quinquenios.jl","exportar_quinquenios.py","analisis_quinquenios.txt")]
    push!(sources,@__FILE__)
    manifest=Dict("new_sources_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in sources),
        "existing_files_modified"=>String[],"data_export"=>joinpath(folder,"tablas_quinquenales.toml"),
        "outputs_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in readdir(folder;join=true) if isfile(p)))
    open(joinpath(folder,"manifiesto_integracion.toml"),"w") do io
        TOML.print(io,manifest;sorted=true)
    end
    println(validation)
end

# Requiere una exportación validada y registra resultados nuevos, sin habilitar E3/E4 para optimizar.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==2 || error("Uso: quinquenios.jl carpeta_exportada python_executable")
    comprobar(abspath(ARGS[1]),abspath(ARGS[2]))
end
