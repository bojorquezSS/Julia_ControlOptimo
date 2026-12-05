module AuditoriaContadorIncidencias

using TOML, SHA, Dates
include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const RAIZ = normpath(joinpath(@__DIR__,".."))
const FLUJOS = ("vacunacion","If","Im","LSIL","HSIL","CC")
const SEXOS = ("female","female","male","female","female","female")
const EJECUCIONES_CONTADOR = Dict(:E1=>"contador_E1_20261201T160239491Z",
    :E2=>"contador_E2_20261201T160312502Z")

# Obtiene una huella binaria sin modificar la fuente.
huella(path) = bytes2hex(sha256(read(path)))

# Reutiliza los flujos científicos originales y añade únicamente u*Sf para la auditoría.
function flujos(t,x,u,data,year)
    f = C.flujos_nuevos(t,x,data;annual_year=year)
    return [C.flujo_vacunacion_tr4(u,x[1]),f.q_If,f.q_Im,f.q_L,f.q_H,f.q_C]
end

# Comprueba un mapa de huellas preservadas y devuelve sus rutas para el manifiesto nuevo.
function verificar_mapa(mapa)
    # Contrasta cada archivo con su procedencia registrada, incluidos código y figuras.
    for (path,expected) in mapa
        huella(path)==expected || error("Cambió una fuente registrada: "*path)
    end
    return collect(keys(mapa))
end

# Integra los seis flujos por año sobre tablas guardadas y contrasta con la salida densa reintegrada.
function integrar_flujos(U,saved,replay,data,cfg,scenario)
    n = cfg.muestras_por_año
    annual,adaptive = zeros(length(U),6),zeros(length(U),6)
    rows = Any[]
    minimum_flow = Inf
    # Fija el proveedor y el control del año también en el extremo derecho de cada cuadratura.
    for (i,year) in enumerate(C.años_control(cfg))
        indices = (i-1)*n+1:i*n+1
        times = saved.t[indices]
        a,b = year-2016.,year-2015.
        first(times)==a && last(times)==b || error("Calendario anual incompatible")
        samples = reduce(vcat,[permutedims(flujos(t,saved.x[k,1:8],U[i],data,year))
            for (t,k) in zip(times,indices)])
        minimum_flow = min(minimum_flow,minimum(samples))
        # Reutiliza Simpson del contador; con factor uno integra cada flujo sin cambiar sus unidades.
        for j in eachindex(FLUJOS)
            annual[i,j] = C.integral_anual_vacunacion_tr4(1.,times,samples[:,j])
            sol = replay.segments[i]
            adaptive[i,j] = C.integral_adaptativa_contador_tr4(
                t->flujos(t,sol(t)[1:8],U[i],data,year)[j],a,b,cfg)
            push!(rows,(year,scenario,FLUJOS[j],annual[i,j],adaptive[i,j],
                abs(annual[i,j]-adaptive[i,j])))
        end
    end
    return (annual=annual,adaptive=adaptive,rows=rows,minimum_flow=minimum_flow)
end

# Audita exactamente los CSV que originaron las figuras indicadas y recupera incidencias por sexo.
function auditar_experimento(id,parent)
    folder = joinpath(parent,id==:E1 ? "E1_inicio_2024" : "E2_inicio_2016")
    ispath(folder) && error("No se sobrescriben carpetas de auditoría")
    mkpath(folder)
    source_folder = joinpath(RAIZ,"resultados",EJECUCIONES_CONTADOR[id])
    counter_path = joinpath(source_folder,"manifiesto_contador.toml")
    validation_path = joinpath(source_folder,"validacion_contador.toml")
    graphics_path = joinpath(source_folder,"manifiesto_figuras.toml")
    cm,cv,gm = TOML.parsefile.((counter_path,validation_path,graphics_path))
    paths = [counter_path,validation_path,graphics_path]
    append!(paths,verificar_mapa(cm["source_and_code_sha256"]))
    append!(paths,verificar_mapa(cm["output_sha256"]))
    append!(paths,verificar_mapa(gm["inputs_sha256"]))
    # Verifica las cinco imágenes existentes sin regenerarlas ni abrir una ruta de exportación.
    for (name,expected) in gm["images_sha256"]
        path = joinpath(gm["figures_path"],name)
        huella(path)==expected || error("Cambió la figura: "*path)
        push!(paths,path)
    end
    gm["counter_manifest"]==counter_path && gm["counter_validation"]==validation_path || error("Vínculo de figuras incorrecto")
    seleccion = C.seleccionar_experimento(id)
    cm["accepted_control_reference"]==gm["source_result_id"]==seleccion.referencia || error("Referencia óptima incorrecta")
    entry = joinpath(seleccion.raiz,"configuracion","datos_control_f1_original.toml")
    cfg = C.configuracion_perfil(seleccion.perfil,entry)
    data = C.cargar_datos(cfg)
    csv = gm["counter_csv"]
    table = C.leer_tabla_figuras(csv)
    table.columnas==["year","coverage_nominal_percent","effective_rate_per_year","annual_normalized",
        "annual_per_100000","cumulative_normalized","cumulative_per_100000"] || error("Columnas desconocidas")
    counts = table.valores
    rates = C.leer_tabla_figuras(joinpath(seleccion.referencia,"control_anual.csv")).valores
    st = C.leer_tabla_figuras(joinpath(seleccion.referencia,"trayectoria_controlada.csv")).valores
    saved = (t=st[:,1],x=st[:,3:11])
    cfpath = cm["counterfactual_manifest"]
    cfmeta = TOML.parsefile(cfpath)
    cf_csv = joinpath(dirname(cfpath),"trayectoria_sin_vacunacion.csv")
    huella(cf_csv)==cfmeta["trajectory_sha256"] || error("Contrafactual alterado")
    cf_table = C.leer_tabla_figuras(cf_csv).valores
    cf = (t=cf_table[:,1],x=cf_table[:,3:11])
    cf_rates = cfmeta["annual_rates"]
    all(iszero,cf_rates) || error("El contrafactual debe tener u=0")
    cfmeta["signature"]["rtol"]==cfg.rtol_integracion && cfmeta["signature"]["atol"]==cfg.atol_integracion &&
        cfmeta["signature"]["samples_per_year"]==cfg.muestras_por_año || error("Tolerancias incompatibles")
    cfmeta["signature"]["snapshot_sha256"]==huella(entry) || error("Parámetros contrafactuales incompatibles")
    append!(paths,verificar_mapa(cfmeta["signature"]["scientific_code_sha256"]))
    append!(paths,data.raw["provenance"]["paths"])
    push!(paths,@__FILE__,entry,joinpath(seleccion.referencia,"validacion.toml"))
    paths = unique(abspath.(paths))
    before = Dict(p=>huella(p) for p in paths)
    U = rates[:,2]
    replay = C.reintegrar(U,data,cfg)
    zero_replay = C.reintegrar(cf_rates,data,cfg;x0=copy(saved.x[1,1:8]))
    replay.t==saved.t==cf.t==zero_replay.t || error("Calendarios desalineados")
    optimal = integrar_flujos(U,saved,replay,data,cfg,"optimal")
    baseline = integrar_flujos(cf_rates,cf,zero_replay,data,cfg,"no_new_vaccination")
    tol = cv["tolerances"] # Conserva exactamente las tolerancias existentes del contador.
    annual = optimal.annual[:,1]
    # Recalcula el contador con su propia rutina original para conservar incluso el orden aritmético.
    for (i,year) in enumerate(C.años_control(cfg))
        indices = (i-1)*cfg.muestras_por_año+1:i*cfg.muestras_por_año+1
        annual[i] = C.integral_anual_vacunacion_tr4(U[i],saved.t[indices],saved.x[indices,1])
    end
    optimal.annual[:,1] .= annual
    cumulative = cumsum(annual)
    saved_validation = TOML.parsefile(joinpath(seleccion.referencia,"validacion.toml"))
    original_weights = [cfg.pesos.A_If,cfg.pesos.A_Im,cfg.pesos.A_L,cfg.pesos.A_H,cfg.pesos.A_C]
    parts = [saved_validation["cost_components"][name] for name in ("HPV_f","HPV_m","LSIL","HSIL","CC")]
    totals_opt,totals_zero = vec(sum(optimal.annual;dims=1)),vec(sum(baseline.annual;dims=1))
    delta = totals_zero-totals_opt # Positivo significa menor incidencia acumulada con la política óptima.
    cost_tol = cfg.tolerancia_costo_absoluta+cfg.tolerancia_costo_relativa*max(1.,abs(saved_validation["independent_cost_integral"]))
    err_opt = maximum(abs.(replay.x-saved.x))
    err_zero = maximum(abs.(zero_replay.x-cf.x))
    integral_error = max(maximum(abs.(optimal.annual-optimal.adaptive)),maximum(abs.(baseline.annual-baseline.adaptive)))
    checks = Dict("accepted_sources"=>C.verificar_experimento(seleccion) && cv["accepted"] && all(values(cv["checks"])),
        "e2_mesh_four"=>id!=:E2 || saved_validation["subintervals_per_year"]==4,
        "annual_controls_exact"=>counts[:,1]==rates[:,1] && counts[:,3]==U && counts[:,2]==100 .* rates[:,3],
        "annual_constant_controls"=>all(C.control_anual(t,U,cfg)==U[i]
            for (i,year) in enumerate(C.años_control(cfg)) for t in (year-2016.,year-2015.5,prevfloat(year-2015.))),
        "annual_flow_integral"=>all(abs.(annual-counts[:,4]).<=tol["counter_atol"] .+ tol["counter_rtol"] .* abs.(counts[:,4])),
        "cumulative_sum"=>all(abs.(cumulative-counts[:,6]).<=tol["counter_atol"]),
        "nonnegative_flows"=>min(optimal.minimum_flow,baseline.minimum_flow)>=0.,
        "nondecreasing_counter"=>all(diff(vcat(0.,counts[:,6])).>=0.),
        "scale_100000"=>counts[:,5]==100000 .* counts[:,4] && counts[:,7]==100000 .* counts[:,6],
        "exact_original_csv_integrals"=>annual==counts[:,4] && cumulative==counts[:,6],
        "figure_sources_consistent"=>cm["figures_path"]==gm["figures_path"] && cm["display_scale"]==gm["counter_scale"]==100000,
        "counterfactual_zero"=>all(iszero,baseline.annual[:,1]) && all(values(cfmeta["checks"])),
        "initial_states_identical"=>saved.x[1,1:8]==cf.x[1,1:8]==C.estado_inicio(data,cfg),
        "saved_trajectories_reproduced"=>max(err_opt,err_zero)<=cfg.tolerancia_estado,
        "independent_quadrature_optimal"=>all(abs.(optimal.annual-optimal.adaptive).<=tol["counter_atol"] .+ tol["counter_rtol"] .* abs.(optimal.adaptive)),
        "independent_quadrature_counterfactual"=>all(abs.(baseline.annual-baseline.adaptive).<=tol["counter_atol"] .+ tol["counter_rtol"] .* abs.(baseline.adaptive)),
        "accepted_incidence_components"=>maximum(abs.(totals_opt[2:6].*original_weights-parts))<=cost_tol,
        "counterfactual_cost"=>abs(zero_replay.x[end,9]-saved_validation["zero_vaccination_cost"])<=cost_tol,
        "original_sources_unchanged"=>C.verificar_fuentes(data) && before==Dict(p=>huella(p) for p in paths))
    all(values(checks)) || error("Falló la auditoría: "*string(checks))
    cp(csv,joinpath(folder,"vacunaciones_anuales.csv")) # Copia exacta del CSV que originó la figura.
    flow_rows = Any[]
    # Exporta incidencias y acumulados por escenario sin mezclar referencias femeninas y masculinas.
    for (scenario,result) in (("optimal",optimal),("no_new_vaccination",baseline))
        accumulated = cumsum(result.annual;dims=1)
        # Conserva el horizonte completo de cada experimento y el cierre de cada año.
        for (i,year) in enumerate(C.años_control(cfg)),j in eachindex(FLUJOS)
            push!(flow_rows,(year,scenario,FLUJOS[j],SEXOS[j],result.annual[i,j],100000result.annual[i,j],
                accumulated[i,j],100000accumulated[i,j]))
        end
    end
    C.guardar_csv(joinpath(folder,"flujos_anuales.csv"),["year","scenario","flow","sex_reference",
        "annual_normalized","annual_per_100000","cumulative_normalized","cumulative_per_100000"],flow_rows)
    C.guardar_csv(joinpath(folder,"comparacion_flujos.csv"),["flow","sex_reference","optimal_normalized",
        "counterfactual_normalized","avoided_normalized","optimal_per_100000","counterfactual_per_100000","avoided_per_100000"],
        [(FLUJOS[j],SEXOS[j],totals_opt[j],totals_zero[j],delta[j],100000totals_opt[j],100000totals_zero[j],100000delta[j]) for j in eachindex(FLUJOS)])
    C.guardar_csv(joinpath(folder,"cuadratura_independiente.csv"),["year","scenario","flow","simpson_normalized",
        "adaptive_normalized","absolute_error"],vcat(optimal.rows,baseline.rows))
    ratio_rows = Any[]
    # Calcula únicamente cocientes con la misma referencia femenina y beneficio estrictamente positivo.
    for j in (2,6)
        status = delta[j]>0 ? "defined_same_female_model_reference" : "pending_nonpositive_denominator"
        ratio = delta[j]>0 ? totals_opt[1]/delta[j] : NaN
        push!(ratio_rows,(FLUJOS[j],totals_opt[1],delta[j],ratio,status,"absolute_population_mapping_not_available"))
    end
    C.guardar_csv(joinpath(folder,"indicadores_derivados.csv"),["avoided_flow","vaccination_normalized",
        "avoided_normalized","normalized_ratio","reference_status","absolute_interpretation"],ratio_rows)
    validation = Dict("accepted"=>true,"checks"=>checks,"optimizer_used"=>false,"new_figures_generated"=>false,
        "max_optimal_trajectory_error"=>err_opt,"max_counterfactual_trajectory_error"=>err_zero,
        "max_independent_integral_error"=>integral_error,"max_counter_integral_error"=>maximum(abs.(annual-counts[:,4])),
        "max_cumulative_error"=>maximum(abs.(cumulative-counts[:,6])),"counterfactual_vaccination_total"=>totals_zero[1],
        "stored_normalized_total"=>counts[end,6],"stored_total_per_100000"=>counts[end,7],
        "sum_annual_normalized"=>sum(annual),"sum_vs_stored_roundoff"=>sum(annual)-counts[end,6],
        "counter_tolerances_unchanged"=>tol,"cost_tolerance_original"=>cost_tol,"state_tolerance_original"=>cfg.tolerancia_estado,
        "quadrature_note"=>"Both original tolerances preserved; annual endpoints use fixed u_y and annual_year=y")
    C.escribir_toml(joinpath(folder,"validacion_auditoria.toml"),validation)
    C.escribir_toml(joinpath(folder,"parametros_y_metodo.toml"),Dict("profile"=>seleccion.perfil,"parameters_snapshot"=>data.raw,
        "method"=>"Original reintegrar Vern9(lazy=false); saved samples Simpson n=200; independent scalar Vern9 quadrature",
        "integration_rtol"=>cfg.rtol_integracion,"integration_atol"=>cfg.atol_integracion,
        "samples_per_year"=>cfg.muestras_por_año,"annual_provider_fixed_at_endpoints"=>true))
    outputs = readdir(folder;join=true)
    metadata = Dict("experiment"=>string(id),"optimal_reference"=>seleccion.referencia,"counterfactual_manifest"=>cfpath,
        "counter_source_csv"=>csv,"counter_source_manifest"=>counter_path,"figures_source_manifest"=>graphics_path,
        "initial_year"=>cfg.año_inicio,"terminal_year"=>cfg.año_terminal,"annual_controls"=>length(U),
        "optimizer_used"=>false,"new_figures_generated"=>false,"scientific_code_modified"=>false,
        "julia_version"=>string(VERSION),"audit_code"=>@__FILE__,"source_sha256"=>before,
        "flow_definitions"=>Dict("vacunacion"=>"u_y*Sf","If"=>"lambda_f*(Sf+(1-eV)*Vf)","Im"=>"lambda_m*Sm",
            "LSIL"=>"PL*If","HSIL"=>"PH*L","CC"=>"PrC*H"),
        "units"=>"Integrated transition events per sex-specific normalized reference population; display multiplied by 100000",
        "ratio_compatibility"=>"Vaccination; female infection; CC share the same female compartment normalization within each matched optimal-counterfactual pair",
        "absolute_ratio_status"=>"Population mapping unavailable; no clinical efficacy or economic interpretation",
        "source_preservation_report"=>joinpath(parent,"validacion_preservacion.json"),
        "output_sha256"=>Dict(p=>huella(p) for p in outputs))
    C.escribir_toml(joinpath(folder,"manifiesto_auditoria.toml"),metadata)
    println("Auditoría ",id,": ",folder,"; checks=",length(checks),"; error cuadratura=",integral_error)
    println("TOTAL ",id," ",counts[end,6]," ",counts[end,7])
    # Presenta resultados derivados sin redondear los valores usados en las comprobaciones.
    for j in eachindex(FLUJOS)
        println(id," ",FLUJOS[j]," ",totals_opt[j]," ",totals_zero[j]," ",delta[j]," ratio=",delta[j]>0 ? totals_opt[1]/delta[j] : NaN)
    end
    return (id=id,folder=folder,counts=counts,saved=saved,totals=totals_opt,delta=delta,ratios=ratio_rows)
end

# Compara únicamente el periodo común 2024–2040 y registra las distintas condiciones iniciales.
function comparar(e1,e2,parent)
    folder = joinpath(parent,"comparacion_2024_2040")
    ispath(folder) && error("La comparación ya existe")
    mkpath(folder)
    rows = Any[]
    # Mantiene las trayectorias propias; no sustituye la condición inicial de E2 en 2024 por la de E1.
    for year in 2024:2040
        a = e1.counts[findfirst(==(year),e1.counts[:,1]),4]
        b = e2.counts[findfirst(==(year),e2.counts[:,1]),4]
        push!(rows,(year,a,b,b-a,100000a,100000b,100000(b-a)))
    end
    a,b = sum(row[2] for row in rows),sum(row[3] for row in rows)
    C.guardar_csv(joinpath(folder,"vacunaciones_periodo_comun.csv"),["year","e1_normalized","e2_normalized",
        "e2_minus_e1_normalized","e1_per_100000","e2_per_100000","e2_minus_e1_per_100000"],rows)
    C.guardar_csv(joinpath(folder,"totales_periodo_comun.csv"),["initial_year","last_year","e1_normalized","e2_normalized",
        "e1_per_100000","e2_per_100000","absolute_difference_per_100000","e2_minus_e1_percent_relative_to_e1"],
        [(2024,2040,a,b,100000a,100000b,100000abs(b-a),100(b-a)/a)])
    initial_rows = [(string(e.id),e.saved.x[findfirst(==(8.),e.saved.t),1:8]...) for e in (e1,e2)]
    C.guardar_csv(joinpath(folder,"estados_inicio_2024.csv"),["experiment","Sf","Vf","If","L","H","Cf","Sm","Im"],initial_rows)
    initial_different = initial_rows[1][2:end]!=initial_rows[2][2:end]
    @assert initial_different
    metadata = Dict("initial_year"=>2024,"last_year"=>2040,"t0"=>8.,"tf"=>25.,
        "e1_normalized"=>a,"e2_normalized"=>b,"e1_per_100000"=>100000a,"e2_per_100000"=>100000b,
        "signed_difference_e2_minus_e1_normalized"=>b-a,"absolute_difference_per_100000"=>100000abs(b-a),
        "percentage_relative_to_e1"=>100(b-a)/a,"different_initial_epidemiological_states_2024"=>initial_different,
        "interpretation"=>"Own trajectories and distinct states at 2024; not policies applied to a common 2024 initial condition",
        "source_manifests"=>[joinpath(e.folder,"manifiesto_auditoria.toml") for e in (e1,e2)],
        "source_sha256"=>Dict(joinpath(e.folder,"vacunaciones_anuales.csv")=>huella(joinpath(e.folder,"vacunaciones_anuales.csv")) for e in (e1,e2)),
        "output_sha256"=>Dict(p=>huella(p) for p in readdir(folder;join=true)),"optimizer_used"=>false,"new_figures_generated"=>false)
    C.escribir_toml(joinpath(folder,"manifiesto_comparacion.toml"),metadata)
    println("COMÚN ",a," ",b," diferencia=",100000(b-a)," porcentaje=",100(b-a)/a)
end

# Ejecuta únicamente recuperación, reintegración de políticas fijas y comprobaciones numéricas.
function ejecutar(parent)
    isfile(joinpath(parent,"huellas_previas.json")) || error("Se requiere una instantánea previa de preservación")
    e1 = auditar_experimento(:E1,parent)
    e2 = auditar_experimento(:E2,parent)
    comparar(e1,e2,parent)
    println("Auditoría terminada: ",parent)
end

end

# Exige una carpeta nueva preparada para la auditoría y no ofrece opciones de optimización.
if abspath(PROGRAM_FILE)==@__FILE__
    length(ARGS)==1 || error("Uso: auditar_contador_incidencias.jl carpeta_auditoria")
    AuditoriaContadorIncidencias.ejecutar(abspath(only(ARGS)))
end
