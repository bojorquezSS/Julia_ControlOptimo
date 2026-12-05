using Test, TOML, SHA, Dates, ForwardDiff, LinearAlgebra

# Carga cada conjunto existente en un ámbito aislado para conservar sus comprobaciones.
module PruebasCampo
end
module PruebasControl
end
module PruebasE1E2
end

# Aísla las implementaciones históricas sin ejecutar sus puntos de entrada.
module OriginalE1
include(joinpath(@__DIR__, "..", "experimentos", "J1", "E1_inicio_2024", "codigo", "tr4_control_directo.jl"))
end
module OriginalE2
include(joinpath(@__DIR__, "..", "experimentos", "J1", "E2_inicio_2016", "refinamientos", "malla_4", "run_20261127T230228745842Z", "codigo", "refinar_e2.jl"))
end
include(joinpath(@__DIR__,"..","tr4_control_directo.jl"))
const C = Tr4ControlDirecto
const R = OriginalE2.RefinamientoE2
const NM = C.NM

# Evalúa residuos originales y derivadas en un punto del NLP sin resolverlo.
function evaluar_nlp(nlp,w)
    lambda = .01 .* cos.(collect(1:nlp.meta.ncon))
    return (objetivo=NM.obj(nlp,w),restricciones=NM.cons(nlp,w),
        gradiente=NM.grad(nlp,w),jacobiano=NM.jac(nlp,w),hessiano=NM.hess(nlp,w,lambda))
end

# Contrasta la transcripción actual con la transcripción congelada del experimento.
function probar_transcripcion(seleccion,data,cfg,O,old_data,old_cfg,replay)
    problema = C.construir_problema(data,cfg)
    nuevo = C.preparar_discretizacion(problema,data,cfg,seleccion)
    viejo_ocp = O.construir_problema(old_data,old_cfg)
    viejo_init = O.construir_inicializacion(nuevo.U0,old_data,old_cfg)
    viejo_docp = C.CD.direct_transcription(viejo_ocp,:adnlp,:ipopt;time_grid=nuevo.grid,
        disc_method=old_cfg.esquema,init=viejo_init,adnlp_backend=old_cfg.backend_ad)
    viejo_nlp, viejo_mapa = seleccion.id == :E1 ? (viejo_docp.nlp,nothing) : R.reducir_nlp(viejo_docp,4)
    @test nuevo.docp.dim_NLP_variables == viejo_docp.dim_NLP_variables
    @test nuevo.docp.dim_NLP_constraints == viejo_docp.dim_NLP_constraints
    # Compara semillas y todas las cotas sin tolerancias añadidas.
    for nombre in (:x0,:lvar,:uvar,:lcon,:ucon)
        @test getproperty(nuevo.nlp.meta,nombre) == getproperty(viejo_nlp.meta,nombre)
    end
    if seleccion.id == :E2
        @test nuevo.reduction == viejo_mapa
        @test length(unique(nuevo.reduction.annual)) == 25
        @test C.leer_numeros(joinpath(seleccion.referencia,"mapa_variables.csv"))[:,2] == nuevo.reduction.map
        @test C.patrones_reducidos(nuevo.docp,nuevo.reduction) == R.patrones_reducidos(viejo_docp,viejo_mapa)
    else
        mapa = C.mapa_anual(nuevo.docp,1)
        @test length(unique(mapa.annual)) == 17
        @test mapa.map == collect(1:length(mapa.map))
    end
    puntos = [copy(nuevo.nlp.meta.x0),nuevo.nlp.meta.x0 .+ 1e-5 .* sin.(collect(1:nuevo.nlp.meta.nvar))]
    if seleccion.id == :E2
        push!(puntos,C.leer_numeros(joinpath(seleccion.referencia,"variables_nlp_reducido.csv"))[:,2])
    end
    errores = Dict(string(k)=>0. for k in (:objetivo,:restricciones,:gradiente,:jacobiano,:hessiano))
    # Compara función, restricciones y derivadas completas en semilla, perturbación y solución guardada.
    for w in puntos
        a,b = evaluar_nlp(nuevo.nlp,w),evaluar_nlp(viejo_nlp,w)
        # Exige igualdad de los valores y de la estructura dispersa de ambas versiones.
        for nombre in keys(a)
            av,bv = getproperty(a,nombre),getproperty(b,nombre)
            diferencia = av isa Number ? abs(av-bv) : maximum(abs.(av-bv);init=0.)
            errores[string(nombre)] = max(errores[string(nombre)],diferencia)
            @test av == bv
        end
    end
    if seleccion.id == :E2
        w = puntos[end]
        full = w[nuevo.reduction.map]
        direction = .001 .* sin.(collect(1:length(w)))
        lambda = .01 .* cos.(collect(1:nuevo.nlp.meta.ncon))
        f = v -> C.CD.DOCP_objective(v[nuevo.reduction.map],nuevo.docp)
        # Evalúa las restricciones completas en el subespacio de controles anuales.
        function restricciones(v)
            salida = similar(v,nuevo.docp.dim_NLP_constraints)
            C.CD.DOCP_constraints!(salida,v[nuevo.reduction.map],nuevo.docp)
            return salida
        end
        grad_error = abs(dot(NM.grad(nuevo.nlp,w),direction)-ForwardDiff.derivative(a->f(w+a*direction),0.))
        jac_error = maximum(abs.(NM.jac(nuevo.nlp,w)*direction-
            vec(ForwardDiff.jacobian(a->restricciones(w+a[1]*direction),[0.]))))
        lagrangiano = a -> f(w+a*direction)+dot(lambda,restricciones(w+a*direction))
        segunda = ForwardDiff.derivative(a->ForwardDiff.derivative(lagrangiano,a),0.)
        hess_error = abs(dot(direction,Symmetric(NM.hess(nuevo.nlp,w,lambda),:L)*direction)-segunda)
        @test NM.obj(nuevo.nlp,w) == C.CD.DOCP_objective(full,nuevo.docp)
        @test NM.cons(nuevo.nlp,w) == restricciones(w)
        @test grad_error < 1e-10
        @test jac_error < 1e-10
        @test hess_error < 1e-10
        guardada = TOML.parsefile(joinpath(seleccion.referencia,"validacion.toml"))
        @test abs(NM.obj(nuevo.nlp,w)-guardada["mayer_terminal_z"]) <= 1e-12
        cons = NM.cons(nuevo.nlp,w)
        violacion = max(maximum(nuevo.nlp.meta.lcon-cons),maximum(cons-nuevo.nlp.meta.ucon),
            maximum(nuevo.nlp.meta.lvar-w),maximum(w-nuevo.nlp.meta.uvar),0.)
        @test violacion <= 1e-8
        @test full == puntos[end][viejo_mapa.map]
        # Comprueba la constancia exacta del control en todos los subintervalos.
        for i in 1:nuevo.docp.time.steps
            @test only(C.CD.get_OCP_control_at_time_step(full,nuevo.docp,i)) == w[nuevo.reduction.annual[div(i-1,4)+1]]
        end
        errores["gradiente_direccional"] = grad_error
        errores["jacobiano_direccional"] = jac_error
        errores["hessiano_direccional"] = hess_error
        errores["violacion_restricciones_guardadas"] = violacion
        # Recupera exclusivamente estadísticos archivados; no calcula una solución nueva.
        multiplicadores = C.leer_numeros(joinpath(seleccion.referencia,"multiplicadores_restricciones.csv"))[:,2]
        stats = C.CD.SolverCore.GenericExecutionStats{Float64,Vector{Float64},Vector{Float64},Any}(
            status=Symbol(guardada["optimizer_status"]),solution=copy(w),
            objective=guardada["mayer_terminal_z"],primal_feas=guardada["optimizer_constraint_violation"],
            dual_feas=guardada["optimizer_dual_feasibility"],multipliers=multiplicadores,
            multipliers_L=zeros(length(w)),multipliers_U=zeros(length(w)),iter=guardada["optimizer_iterations"])
        a = C.reconstruir_solucion(nuevo.docp,stats,nuevo.reduction,cfg)
        b = R.reconstruir_solucion(viejo_docp,stats,viejo_mapa,old_cfg)
        @test a[2:end] == b[2:end]
        @test a[2] == C.leer_numeros(joinpath(seleccion.referencia,"control_anual.csv"))[:,2]
        nueva_validacion,original,errores_nodos = C.validar_refinamiento(
            a[1],a[2],a[3],a[4],a[5],replay,data,cfg,nuevo.docp,nuevo.reduction,4)
        vieja_validacion,vieja_original,viejos_errores = R.validar_refinamiento(
            b[1],b[2],b[3],b[4],b[5],replay,old_data,old_cfg,viejo_docp,viejo_mapa,4)
        @test nueva_validacion == vieja_validacion
        @test original == vieja_original
        @test errores_nodos == viejos_errores
        @test nueva_validacion["checks"] == guardada["checks"]
        @test nueva_validacion["accepted"]
    else
        # Reconstruye la trayectoria guardada de E1 únicamente para probar sus validadores.
        guardada = TOML.parsefile(joinpath(seleccion.referencia,"validacion.toml"))
        tabla = C.leer_numeros(joinpath(seleccion.referencia,"nodos_metodo_directo.csv"))
        U = C.leer_numeros(joinpath(seleccion.referencia,"control_anual.csv"))[:,2]
        sol = C.CM.build_solution(problema,tabla[:,1],tabla[:,3:11],
            t->C.control_anual(t,U,cfg),Float64[],t->zeros(9);
            objective=guardada["mayer_terminal_z"],iterations=guardada["optimizer_iterations"],
            constraints_violation=guardada["optimizer_constraint_violation"],
            message=guardada["optimizer_message"],status=Symbol(guardada["optimizer_status"]),successful=true)
        nueva_validacion = C.validar_solucion(sol,U,replay,data,cfg)
        vieja_validacion = O.validar_solucion(sol,U,replay,old_data,old_cfg)
        @test nueva_validacion == vieja_validacion
        @test nueva_validacion["checks"] == guardada["checks"]
        @test nueva_validacion["accepted"]
    end
    return Dict("diferencias"=>errores,"variables_completas"=>nuevo.docp.dim_NLP_variables,
        "variables_nlp"=>nuevo.nlp.meta.nvar,"restricciones"=>nuevo.nlp.meta.ncon,
        "controles_independientes"=>length(C.años_control(cfg)),"puntos_comparados"=>length(puntos))
end

# Compara datos, ecuaciones, políticas y reintegración con la versión preservada.
function probar_experimento(id,destination)
    seleccion = C.seleccionar_experimento(id)
    contexto = C.preparar_ejecucion(seleccion;carpeta=joinpath(destination,string(id)))
    data,cfg = contexto.datos,contexto.cfg
    O = id == :E1 ? OriginalE1.Tr4ControlDirecto : R.C
    old_cfg = O.ConfiguracionControl(año_inicio=cfg.año_inicio,instantanea=cfg.instantanea)
    old_data = O.cargar_datos(old_cfg)
    @test C.verificar_experimento(seleccion)
    @test data.raw == old_data.raw
    @test data.history == old_data.history
    @test cfg.pesos == old_cfg.pesos
    @test C.estado_inicio(data,cfg) == O.Tr4Configuracion.estado_inicio(old_data,old_cfg)
    # Compara cada opción numérica con los valores predeterminados originales.
    for nombre in fieldnames(typeof(old_cfg))
        @test getproperty(cfg,nombre) == getproperty(old_cfg,nombre)
    end
    x = C.estado_inicio(data,cfg)
    # Revisa ambos extremos y puntos interiores de todos los años controlados.
    for year in C.años_control(cfg), fraction in (0.,.25,.5,.75,1.)
        t = year-2016+fraction
        @test C.tasas_control(t,data;annual_year=year) == O.Tr4Configuracion.tasas_control(t,old_data;annual_year=year)
        p = C.parametros_control(data;annual_year=year)
        op = O.Tr4Configuracion.parametros_control(old_data;annual_year=year)
        @test C.Tr4F0F1.F0(t,x,p) == O.Tr4F0F1.F0(t,x,op)
        @test C.Tr4F0F1.F1(x) == O.Tr4F0F1.F1(x)
        @test C.limite_control(t,data,cfg) == O.Tr4Configuracion.limite_control(t,old_data,old_cfg)
        # Revisa control nulo, interior y máximo anual sin volver a calibrar.
        for u in (0.,.01,C.limite_control(year-2016.,data,cfg))
            @test C.componentes_costo(t,x,u,data,cfg;annual_year=year) == O.componentes_costo(t,x,u,old_data,old_cfg;annual_year=year)
            @test C.dinamica_mayer(t,[x;0.],u,data,cfg;annual_year=year) == O.dinamica_mayer(t,[x;0.],u,old_data,old_cfg;annual_year=year)
            @test C.dinamica_mayer(t,[x;0.],u,data,cfg;annual_year=year)[1:8] == C.Tr4F0F1.F0(t,x,p)+u*C.Tr4F0F1.F1(x)
        end
    end
    resultado = C.validar_referencia(contexto)
    U = resultado.U
    viejo = O.reintegrar(U,old_data,old_cfg)
    @test resultado.replay.t == viejo.t
    @test resultado.replay.x == viejo.x
    @test resultado.replay.boundary == viejo.boundary
    @test C.cuadratura_independiente(U,resultado.replay,data,cfg) == O.cuadratura_independiente(U,viejo,old_data,old_cfg)
    transcripcion = probar_transcripcion(seleccion,data,cfg,O,old_data,old_cfg,resultado.replay)
    C.escribir_toml(joinpath(contexto.folder,"transcripcion_y_derivadas.toml"),transcripcion)
    return Dict("referencia"=>seleccion.referencia,"validacion"=>resultado.validation,
        "error_reintegracion_entre_versiones"=>maximum(abs.(resultado.replay.x-viejo.x)),
        "transcripcion"=>transcripcion)
end

# Ejecuta las pruebas existentes y la regresión completa con reportes separados.
function ejecutar(destination)
    mkpath(destination)
    anterior = get(ENV,"TR4_REPORTES_PRUEBAS",nothing)
    ENV["TR4_REPORTES_PRUEBAS"] = joinpath(destination,"campo_vectorial")
    resumen = Dict{String,Any}("optimizer_used"=>false,"julia_version"=>string(VERSION))
    try
        pruebas = @testset "Reorganización Tr4 sin optimizar" begin
            Base.include(PruebasCampo,joinpath(@__DIR__,"runtests.jl"))
            Base.include(PruebasControl,joinpath(@__DIR__,"pruebas_control.jl"))
            Base.include(PruebasE1E2,joinpath(@__DIR__,"regresion_e1_e2.jl"))
            # Verifica las dos formulaciones frente a sus referencias aceptadas.
            for id in (:E1,:E2)
                @testset "$id: equivalencia científica y numérica" begin
                    resumen[string(id)] = probar_experimento(id,destination)
                end
            end
        end
        resumen["passed"] = true
        resumen["test_counts"] = string(Test.get_test_counts(pruebas))
        C.escribir_toml(joinpath(destination,"regresion_reorganizacion.toml"),resumen)
    finally
        if anterior === nothing
            delete!(ENV,"TR4_REPORTES_PRUEBAS")
        else
            ENV["TR4_REPORTES_PRUEBAS"] = anterior
        end
    end
    println("Regresión completa sin ejecutar Ipopt: ",destination)
end

# Crea una salida única o utiliza la carpeta nueva indicada explícitamente.
if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS)<=1 || error("Uso: regresion_reorganizacion.jl [carpeta_nueva]")
    sello = Dates.format(Dates.now(Dates.UTC),"yyyymmddTHHMMSSsss")*"Z"
    destination = isempty(ARGS) ? joinpath(@__DIR__,"..","resultados","regresion_"*sello) : abspath(only(ARGS))
    ispath(destination) && error("La carpeta de salida ya existe")
    ejecutar(destination)
end
