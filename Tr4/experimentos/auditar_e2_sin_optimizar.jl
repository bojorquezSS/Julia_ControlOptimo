using TOML, SHA, Test
include(joinpath(@__DIR__, "J1", "E2_inicio_2016", "codigo", "tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const Q = C.Tr4Configuracion

# Recupera tablas de la ejecución conservada sin recalcular la solución del NLP.
function tabla(path)
    rows = [parse.(Float64,split(s,',')) for s in readlines(path)[2:end] if !isempty(s)]
    return reduce(vcat,permutedims.(rows))
end

# Distingue redondeo de la malla y discrepancias dinámicas sin alterar ninguna validación original.
function auditar(folder)
    cfg = C.ConfiguracionControl(año_inicio=2016,instantanea=joinpath(folder,"datos_control_f1.toml"))
    data = C.cargar_datos(cfg)
    ocp = C.construir_problema(data,cfg)
    requested = collect(0.:25.)
    time = C.OptimalControl.CTDirect.DOCPtime(ocp,25,requested) # Construye solo la malla; no llama a Ipopt.
    actual = time.fixed_grid
    raw = tabla(joinpath(folder,"nodos_metodo_directo.csv"))
    saved = tabla(joinpath(folder,"trayectoria_controlada.csv"))
    controls = tabla(joinpath(folder,"control_anual.csv"))[:,2]
    errors = abs.(raw[:,3:10]-saved[1:200:end,3:10])
    largest = argmax(errors)
    U = collect(1.:25.)
    control_error = 0.
    # Comprueba que la reconstrucción mantiene cada grado de libertad constante dentro de su año.
    for i in 1:25, fraction in (0.,.1,.5,.9,.999999)
        control_error = max(control_error,abs(C.control_anual(i-1+fraction,U,cfg)-U[i]))
    end
    stage_provider_error = 0.
    # Revisa las 75 etapas interiores, incluidas las cercanas a cambios de proveedor.
    for i in 1:25, fraction in (.5-sqrt(15)/10,.5,.5+sqrt(15)/10)
        t = actual[i]+fraction*(actual[i+1]-actual[i])
        unpinned = Q.tasas_control(t,data)
        pinned = Q.tasas_control(t,data;annual_year=2015+i)
        # Los cinco parámetros epidemiológicos deben pertenecer al mismo bloque histórico o futuro.
        for name in (:beta_f,:beta_m,:PL,:PH,:PrC)
            stage_provider_error = max(stage_provider_error,abs(getproperty(unpinned,name)-getproperty(pinned,name)))
        end
    end
    replay = C.reintegrar(controls,data,cfg) # Verificación ODE independiente; no es otra optimización.
    continuity = maximum(maximum(abs.(replay.segments[i].u[end]-replay.segments[i+1].u[1])) for i in 1:24)
    saved_error = maximum(abs.(replay.x-saved[:,3:11]))
    # Conserva una tabla completa de los errores por nodo y estado para localizar el fallo.
    C.guardar_csv(joinpath(folder,"auditoria_error_estados.csv"),
        ["year",String.(C.Tr4F0F1.COMPARTIMENTOS)...],
        [(2016+raw[i,1],errors[i,:]...) for i in axes(errors,1)])
    report = Dict("optimizer_rerun"=>false,"original_validation_changed"=>false,
        "original_annual_control_check"=>false,
        "grid_exact_equality"=>actual==requested,"grid_max_abs_roundoff"=>maximum(abs.(actual-requested)),
        "grid_requested"=>requested,"grid_reconstructed"=>actual,"annual_steps"=>time.steps,
        "annual_independent_controls"=>25,"control_reconstruction_error"=>control_error,
        "stage_historical_provider_error"=>stage_provider_error,
        "continuity_max_abs_error"=>continuity,"saved_reintegration_repeat_max_error"=>saved_error,
        "max_state_error"=>errors[largest],"max_state_error_year"=>2016+raw[largest[1],1],
        "max_state_error_compartment"=>String(C.Tr4F0F1.COMPARTIMENTOS[largest[2]]),
        "acceptance_still_false"=>true,
        "explanation"=>"La comparación exacta de mallas falla por normalización binaria de CTDirect; el error de reintegración de estados sigue superando 1e-7.",
        "script_path"=>@__FILE__,"script_sha256"=>bytes2hex(sha256(read(@__FILE__))),
        "CTDirect_time_source"=>joinpath(pkgdir(C.OptimalControl.CTDirect),"src","docp.jl"),
        "CTDirect_irk_source"=>joinpath(pkgdir(C.OptimalControl.CTDirect),"src","disc","irk.jl"))
    @testset "Auditoría diagnóstica sin optimizar" begin
        @test time.steps == 25
        @test control_error == 0.
        @test stage_provider_error == 0.
        @test continuity == 0.
        @test saved_error == 0.
        @test errors[largest] > cfg.tolerancia_estado
        @test data.raw["state_2016"] == Q.estado_inicio(data,cfg)
    end
    open(joinpath(folder,"auditoria_adicional.toml"),"w") do io
        TOML.print(io,report;sorted=true)
    end
    println("Auditoría: ",report)
end

# Exige una ejecución concreta para no auditar automáticamente otra configuración.
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)==1 || error("Indicar la carpeta de E2")
    auditar(abspath(ARGS[1]))
end

