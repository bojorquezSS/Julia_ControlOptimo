using TOML, SHA, Dates, LinearAlgebra, ForwardDiff
include("refinar_e2.jl")
const R = RefinamientoE2
const C,Q,P,CD = R.C,R.Q,R.P,R.CD

# Resuelve las etapas implícitas GL3 con Newton para aislar el error de integración con controles fijos.
function paso_gl3(t,y,h,u,year,data,cfg,disc)
    initial = C.dinamica_mayer(t,y,u,data,cfg;annual_year=year)
    stages = repeat(initial,3)
    residual = v -> begin
        K = reshape(v,9,3)
        blocks = [K[:,j]-C.dinamica_mayer(t+disc.butcher_c[j]*h,
            y+h*(K*disc.butcher_a[j,:]),u,data,cfg;annual_year=year) for j in 1:3]
        reduce(vcat,blocks)
    end
    converged = false
    # Corrige las 27 pendientes de etapa sin alterar las ecuaciones epidemiológicas ni el costo.
    for iteration in 1:12
        value = residual(stages)
        if maximum(abs.(value))<=1e-13
            converged = true
            break
        end
        stages -= ForwardDiff.jacobian(residual,stages)\value
    end
    converged || error("Newton GL3 no convergió con residual 1e-13")
    return y+h*(reshape(stages,9,3)*disc.butcher_b)
end

# Propaga los mismos 25 controles del candidato original sobre una malla refinada.
function trayectoria_fija(U,k,data,cfg)
    disc,_,_ = CD.Gauss_Legendre_3(25*k,9,1,0,1,9)
    states = Vector{Float64}[vcat(Q.estado_inicio(data,cfg),0.)]
    times = Float64[0.]
    y = copy(states[1])
    # Recorre años completos y conserva su control y proveedor en todos los subintervalos.
    for i in 1:25
        year = 2015+i
        # Divide cada año sin introducir nuevas decisiones de vacunación.
        for j in 1:k
            t = i-1+(j-1)/k
            y = paso_gl3(t,y,1/k,U[i],year,data,cfg,disc)
            push!(states,copy(y))
            push!(times,i-1+j/k)
        end
    end
    return times,reduce(vcat,permutedims.(states))
end

# Compara las tres mallas con política fija y localiza los errores por año y compartimento.
function diagnosticar()
    base = joinpath(@__DIR__,"..","E2_inicio_2016")
    old = joinpath(base,"resultados","run_20261127T214752670Z")
    cfg = C.ConfiguracionControl(año_inicio=2016,instantanea=joinpath(old,"datos_control_f1.toml"))
    data = C.cargar_datos(cfg)
    U = R.leer_numeros(joinpath(old,"control_anual.csv"))[:,2]
    old_nodes = R.leer_numeros(joinpath(old,"nodos_metodo_directo.csv"))
    replay = C.reintegrar(U,data,cfg)
    stamp = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    root = joinpath(@__DIR__,"diagnostico_"*stamp)
    result,figures = joinpath(root,"resultados"),joinpath(root,"figuras")
    mkpath(result)
    mkpath(figures)
    summary,byyear = Any[],Any[]
    peak_errors = Float64[]
    old_match = 0.
    p = P.plot(;xlabel="Año del nodo",ylabel="Error máximo de estados",yscale=:log10,
        title="GL3: controles originales fijos; efecto exclusivo de la malla",legend=:topright)
    # Evalúa 1, 2 y 4 subintervalos con exactamente la misma política y los mismos parámetros.
    for k in (1,2,4)
        times,X = trayectoria_fija(U,k,data,cfg)
        errors = zeros(length(times),8)
        # Evalúa la solución independiente en todos los nodos de integración de cada malla.
        for (j,t) in enumerate(times)
            index = Q.indice_anual(t,cfg)
            errors[j,:] .= abs.(X[j,1:8]-replay.segments[index](t)[1:8])
        end
        location = argmax(errors)
        peak = errors[location]
        push!(peak_errors,peak)
        push!(summary,(k,peak,2016+times[location[1]],String(C.Tr4F0F1.COMPARTIMENTOS[location[2]]),X[end,9]))
        # Separa los máximos de cada año para distinguir transitorios de acumulación sostenida.
        for year in 2016:2040
            indices = findall(t->year-2016 < t <= year-2015,times)
            local_errors = errors[indices,:]
            local_at = argmax(local_errors)
            push!(byyear,(k,year,maximum(local_errors),2016+times[indices[local_at[1]]],
                          String(C.Tr4F0F1.COMPARTIMENTOS[local_at[2]])))
        end
        k==1 && (old_match=maximum(abs.(X[:,1:8]-old_nodes[:,3:10])))
        P.plot!(p,2016 .+ times[2:end],vec(maximum(errors[2:end,:];dims=2));label=string(k)*" subintervalos/año")
        C.guardar_csv(joinpath(result,"errores_politica_fija_malla_"*string(k)*".csv"),
            ["t","year",String.(C.Tr4F0F1.COMPARTIMENTOS)...],
            [(times[j],2016+times[j],errors[j,:]...) for j in eachindex(times)])
    end
    C.guardar_csv(joinpath(result,"convergencia_politica_fija.csv"),
        ["subintervals_per_year","maximum_state_error","calendar_year","state","terminal_z"],summary)
    C.guardar_csv(joinpath(result,"errores_por_año.csv"),
        ["subintervals_per_year","interval_year","maximum_state_error","calendar_year","state"],byyear)
    P.hline!(p,[cfg.tolerancia_estado];label="Tolerancia de estados 1e-7",linestyle=:dash)
    P.savefig(p,joinpath(figures,"errores_politica_fija.png"))
    report = Dict("original_candidate"=>old,"controls_unchanged"=>true,"optimizer_used"=>false,
        "maximum_difference_GL3_and_original_collocation"=>old_match,
        "fixed_control_errors"=>peak_errors,"observed_orders"=>log2.(peak_errors[1:2]./peak_errors[2:3]),
        "newton_stage_residual_tolerance"=>1e-13,"acceptance_tolerances_changed"=>false,
        "script_path"=>@__FILE__,"script_sha256"=>R.huella(@__FILE__),
        "core_path"=>joinpath(@__DIR__,"refinar_e2.jl"),
        "core_sha256"=>R.huella(joinpath(@__DIR__,"refinar_e2.jl")),
        "controls_sha256"=>R.huella(joinpath(old,"control_anual.csv")),
        "source_hashes_unchanged"=>Q.verificar_fuentes(data))
    R.escribir_toml(joinpath(root,"manifiesto_diagnostico.toml"),report)
    println("Diagnóstico fijo: ",root)
    println("Errores: ",peak_errors,"; órdenes: ",report["observed_orders"])
    println("GL3 con política original frente a nodos guardados: ",old_match)
    return root
end

# Ejecuta únicamente el diagnóstico de política fija; nunca llama al optimizador.
if abspath(PROGRAM_FILE)==@__FILE__
    diagnosticar()
end

