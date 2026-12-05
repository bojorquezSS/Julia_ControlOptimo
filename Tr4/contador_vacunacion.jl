# Evalúa exclusivamente eventos de entrada a Vf; u ya contiene la ponderación demográfica.
flujo_vacunacion_tr4(u, Sf) = u * Sf # año⁻¹ por población femenina de referencia.

# Integra muestras equiespaciadas de un solo año mediante Simpson compuesto.
function integral_anual_vacunacion_tr4(u, tiempos, Sf)
    n = length(tiempos)-1
    n > 0 && iseven(n) && length(Sf)==n+1 || error("Simpson requiere muestras anuales pares y alineadas")
    all(isfinite,tiempos) && all(isfinite,Sf) && isfinite(u) && u >= 0 || error("Flujo no finito o control negativo")
    h = 1/n # Cada intervalo representa exactamente un año, nunca el estado al cierre.
    maximum(abs.(diff(tiempos).-h)) <= 64eps(Float64)*max(1.,maximum(abs.(tiempos))) ||
        error("La cuadratura requiere un año completo equiespaciado")
    return u*(h/3)*(Sf[1]+Sf[end]+4sum(Sf[2:2:end-1])+2sum(Sf[3:2:end-2]))
end

# Integra un escalar sobre la salida densa existente sin aumentar el sistema de Mayer.
function integral_adaptativa_contador_tr4(f,a,b,cfg)
    problem = ODEProblem((q,p,t)->f(t),0.,(a,b))
    sol = OrdinaryDiffEq.solve(problem,Vern9(lazy=false);reltol=cfg.rtol_integracion,
        abstol=cfg.atol_integracion,save_everystep=false)
    occursin("Success",string(sol.retcode)) || error("Falló la cuadratura adaptativa del contador")
    return sol.u[end]
end

# Verifica fuentes aceptadas y guarda el contador como posprocesamiento independiente.
function analizar_contador_tr4(U,optimal,counterfactual,cfg_plot,folder,figures)
    motor = motor_contrafactual_tr4()
    if motor !== (@__MODULE__)
        analizar = Base.invokelatest(getfield,motor,:analizar_contador_tr4)
        return Base.invokelatest(analizar,U,optimal,counterfactual,cfg_plot,folder,figures)
    end
    id = cfg_plot.año_inicio == 2024 ? :E1 : :E2
    seleccion = seleccionar_experimento(id)
    reference = seleccion.referencia
    source_names = ("configuracion.toml","validacion.toml","control_anual.csv",
        "trayectoria_controlada.csv","contribuciones_costo.csv")
    sources = [joinpath(reference,name) for name in source_names]
    verificar_fuentes_figuras(seleccion,sources)
    entry = joinpath(seleccion.raiz,"configuracion","datos_control_f1_original.toml")
    cfg = configuracion_perfil(seleccion.perfil,entry)
    data = cargar_datos(cfg)
    saved_cfg = TOML.parsefile(sources[1])
    saved_validation = TOML.parsefile(sources[2])
    rates = leer_tabla_figuras(sources[3]).valores
    trajectory = leer_tabla_figuras(sources[4]).valores
    U == rates[:,2] && optimal.t == trajectory[:,1] && optimal.x == trajectory[:,3:11] ||
        error("El contador exige exactamente el control y la trayectoria aceptados")
    cfg.año_inicio == saved_cfg["año_inicio"] == cfg_plot.año_inicio &&
        cfg.año_terminal == saved_cfg["año_terminal"] == cfg_plot.año_terminal || error("Horizonte incorrecto")
    id != :E2 || saved_validation["subintervals_per_year"] == 4 || error("E2 requiere malla 4")
    years = collect(años_control(cfg))
    n = cfg.muestras_por_año
    length(U)==length(years)==seleccion.perfil["annual_controls"] && rates[:,1]==years || error("Controles anuales incorrectos")
    length(optimal.t)==length(U)*n+1 && size(optimal.x,2)==9 || error("Muestras o estados inesperados")
    cf = counterfactual.replay
    cf.t == optimal.t && cf.x[1,1:8] == optimal.x[1,1:8] || error("Contrafactual desalineado")
    # Registra las fuentes y el código antes de reintegrar únicamente la política fija.
    paths = unique(vcat(sources,[entry,joinpath(seleccion.raiz,"configuracion","perfil.toml"),
        counterfactual.manifest,joinpath(dirname(counterfactual.manifest),"trayectoria_sin_vacunacion.csv"),
        joinpath(@__DIR__,"..","Project.toml"),joinpath(@__DIR__,"..","Manifest.toml")],
        [joinpath(@__DIR__,name) for name in ("contador_vacunacion.jl","graficar_control.jl",
            "f0_f1.jl","configuracion_control.jl","tr4_control_directo.jl","discretizacion_control.jl",
            "validacion_control.jl","resultados_control.jl")]))
    before = Dict(p=>bytes2hex(sha256(read(p))) for p in paths)
    replay = reintegrar(U,data,cfg) # Vern9 y tolerancias originales; no se construye ni resuelve un NLP.
    replay.t == optimal.t || error("La reintegración cambió el calendario")
    annual, independent, balance, refined, zero_counts = (zeros(length(U)) for _ in 1:5)
    annual_constant = true
    # Integra cada año por separado, conservando u_y incluso en el extremo derecho del tramo.
    for (i,year) in enumerate(years)
        a,b = year-2016.,year-2015. # El año 2040 termina en t=25, inicio de 2041.
        indices = (i-1)*n+1:i*n+1
        times = optimal.t[indices]
        first(times)==a && last(times)==b || error("Fronteras anuales incorrectas")
        annual[i] = integral_anual_vacunacion_tr4(U[i],times,optimal.x[indices,1])
        sol = replay.segments[i]
        independent[i] = integral_adaptativa_contador_tr4(t->flujo_vacunacion_tr4(U[i],sol(t)[1]),a,b,cfg)
        dense_times = collect(range(a,b;length=2n+1))
        refined[i] = integral_anual_vacunacion_tr4(U[i],dense_times,[sol(t)[1] for t in dense_times])
        p = parametros_control(data;annual_year=year)
        # Vf' = u*Sf + F0_Vf: el balance resta las salidas; Vf inicial nunca se cuenta como entrada nueva.
        losses = integral_adaptativa_contador_tr4(t->-Tr4F0F1.F0(t,sol(t)[1:8],p)[2],a,b,cfg)
        balance[i] = sol(b)[2]-sol(a)[2]+losses
        zero_counts[i] = integral_anual_vacunacion_tr4(0.,times,cf.x[indices,1])
        annual_constant &= all(t->control_anual(t,U,cfg)==U[i],(a,(a+b)/2,prevfloat(b)))
    end
    cumulative = vcat(0.,cumsum(annual)) # Reinicia el contador en 2024 o 2016, sin sumar Vf inicial.
    displayed, accumulated_displayed = 100000 .* annual,100000 .* cumulative
    atol,rtol = 1e-10,1e-8 # Tolerancias del contador en unidades normalizadas, sin relajar la epidemiología.
    bounds = atol .+ rtol .* abs.(independent)
    trajectory_error = maximum(abs.(replay.x-optimal.x))
    repeat_error = maximum(abs.(refined-annual))
    independent_error = maximum(abs.(annual-independent))
    balance_error = maximum(abs.(annual-balance))
    total_error = abs(last(cumulative)-sum(annual))
    conversion_error = max(maximum(abs.(displayed ./ 100000-annual)),
        maximum(abs.(accumulated_displayed ./ 100000-cumulative)))
    weights = [data.demographic[y-2016+1]["w_f"] for y in years]
    coverage_error = maximum(abs.(tasa_a_cobertura.(U,weights,cfg.T_v)-rates[:,3]))
    checks = Dict("accepted_sources"=>verificar_experimento(seleccion) && saved_validation["accepted"],
        "annual_constant_controls"=>annual_constant,"saved_trajectory_reproduced"=>trajectory_error<=cfg.tolerancia_estado,
        "initial_state_identical"=>optimal.x[1,1:8]==estado_inicio(data,cfg),
        "mayer_still_nine_states"=>size(replay.x,2)==9,
        "annual_integral_matches_adaptive_quadrature"=>all(abs.(annual-independent).<=bounds),
        "annual_integral_matches_vf_balance"=>all(abs.(annual-balance).<=bounds),
        "quadrature_refinement_reproducible"=>all(abs.(annual-refined).<=bounds),
        "final_equals_annual_sum"=>total_error<=atol,
        "nonnegative_and_nondecreasing"=>all(annual.>=0.) && all(diff(cumulative).>=0.),
        "initial_counter_zero"=>first(cumulative)==0.,
        "zero_control_counter_exactly_zero"=>all(iszero,zero_counts) && all(iszero,cumsum(zero_counts)),
        "conversion_per_100000"=>conversion_error<=64eps(Float64),
        "coverage_and_units_verified"=>coverage_error<=1e-13 && cfg.T_v==1.,
        "sources_and_code_unchanged"=>before==Dict(p=>bytes2hex(sha256(read(p))) for p in paths),
        "historical_sources_unchanged"=>verificar_fuentes(data))
    all(values(checks)) || error("Falló la validación del contador: "*string(checks))
    csv = joinpath(folder,"vacunaciones_anuales.csv")
    validation_path = joinpath(folder,"validacion_contador.toml")
    manifest_path = joinpath(folder,"manifiesto_contador.toml")
    any(ispath,(csv,validation_path,manifest_path)) && error("No se sobrescriben análisis anteriores")
    header = ["year","coverage_nominal_percent","effective_rate_per_year","annual_normalized",
        "annual_per_100000","cumulative_normalized","cumulative_per_100000"]
    guardar_csv(csv,header,[(year,100rates[i,3],U[i],annual[i],displayed[i],cumulative[i+1],
        accumulated_displayed[i+1]) for (i,year) in enumerate(years)])
    guardar_csv(joinpath(folder,"vacunaciones_contrafactual.csv"),header,
        [(year,0.,0.,zero_counts[i],0.,0.,0.) for (i,year) in enumerate(years)])
    guardar_csv(joinpath(folder,"comprobacion_integrales.csv"),
        ["year","simpson_saved","adaptive_dense","vf_balance","simpson_double_resolution","tolerance"],
        [(year,annual[i],independent[i],balance[i],refined[i],bounds[i]) for (i,year) in enumerate(years)])
    validation = Dict("accepted"=>all(values(checks)),"checks"=>checks,"optimizer_used"=>false,
        "normalized_total"=>last(cumulative),"total_per_100000"=>last(accumulated_displayed),
        "max_adaptive_quadrature_error"=>independent_error,"max_vf_balance_error"=>balance_error,
        "max_refined_quadrature_error"=>repeat_error,"final_sum_error"=>total_error,
        "max_conversion_error"=>conversion_error,"max_saved_trajectory_error"=>trajectory_error,
        "max_coverage_roundtrip_error"=>coverage_error,"counterfactual_total"=>sum(zero_counts),
        "tolerances"=>Dict("counter_atol"=>atol,"counter_rtol"=>rtol,
            "rule"=>"abs(error_y) <= counter_atol + counter_rtol*abs(adaptive_integral_y)",
            "integration_rtol"=>cfg.rtol_integracion,"integration_atol"=>cfg.atol_integracion,
            "state_tolerance"=>cfg.tolerancia_estado,"samples_per_year"=>n,"refined_samples_per_year"=>2n,
            "coverage_atol"=>1e-13,"conversion_atol"=>64eps(Float64)))
    escribir_toml(validation_path,validation)
    outputs = [csv,validation_path,joinpath(folder,"vacunaciones_contrafactual.csv"),joinpath(folder,"comprobacion_integrales.csv")]
    manifest = Dict("experiment"=>string(id),"accepted_control_reference"=>reference,
        "accepted_control_sha256"=>before[sources[3]],"annual_controls"=>length(U),
        "subintervals_per_year"=>seleccion.subintervalos_por_año,"optimizer_used"=>false,
        "initial_year"=>cfg.año_inicio,"terminal_year"=>cfg.año_terminal,
        "initial_counter"=>0.,"initial_vf_excluded"=>optimal.x[1,2],
        "flow"=>"q_vac(t)=u_y*Sf(t)","time_convention"=>"t=year-2016; annual [y-2016,y-2015]; fixed u_y at both quadrature endpoints",
        "rate_units"=>"year^-1; demographic weighting already included; no additional w_f factor",
        "state_units"=>"normalized female reference population","count_units"=>"vaccinated-compartment entry events per female reference population",
        "display_scale"=>100000,"display_units"=>"entry events per 100,000 reference women",
        "interpretation"=>"Entry events; neither administered doses nor identified unique women",
        "method"=>"Composite Simpson on accepted saved Sf, independently checked with scalar Vern9 on fixed-policy dense replay and Vf stock balance",
        "integrator"=>"Vern9(lazy=false); original annual reintegrar; separate scalar postprocessing only",
        "julia_version"=>string(VERSION),"OrdinaryDiffEq_version"=>string(Base.pkgversion(OrdinaryDiffEq)),
        "counterfactual_manifest"=>counterfactual.manifest,"counterfactual_reused"=>counterfactual.reutilizado,
        "source_and_code_sha256"=>before,"output_sha256"=>Dict(p=>bytes2hex(sha256(read(p))) for p in outputs),
        "figures_path"=>figures,"regenerate_command"=>"julia --project=. Tr4/graficar_control.jl "*string(id))
    escribir_toml(manifest_path,manifest)
    println("Counter ",id,": ",last(accumulated_displayed)," entry events per 100,000 reference women")
    println("Counter manifest: ",manifest_path)
    return (years=years,annual=displayed,cumulative=accumulated_displayed,manifest=manifest_path,
        validation=validation_path,csv=csv)
end

# Ejecuta el análisis y las cinco figuras sin habilitar ninguna ruta de optimización.
if abspath(PROGRAM_FILE) == (@__FILE__) && (@__MODULE__) === Main
    length(ARGS)==1 && ARGS[1] in ("E1","E2") || error("Uso: contador_vacunacion.jl E1|E2")
    include("graficar_control.jl")
    regenerar_figuras(Symbol(only(ARGS)))
end
