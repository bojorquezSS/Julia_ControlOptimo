"""Reorganiza bloques preservados sin cambiar las ecuaciones ni los archivos históricos."""
from pathlib import Path
import hashlib

REPORT = Path(__file__).resolve().parent
ROOT = REPORT.parents[2]
TR4 = ROOT / "Tr4"
OLD = REPORT / "instantanea_previa/Tr4"

# Lee las fuentes anteriores desde la instantánea verificada.
def read(path):
    return path.read_text(encoding="utf-8-sig")

# Escribe exclusivamente los archivos activos aprobados.
def write(name, content):
    (TR4 / name).write_text(content.rstrip() + "\n", encoding="utf-8")

# Extrae un bloque completo entre dos comentarios originales.
def block(text, start, end):
    return text[text.index(start):text.index(end)]

main = read(OLD / "tr4_control_directo.jl")
refined = read(TR4 / "experimentos/J1/refinamiento_E2/refinar_e2.jl")
config = read(OLD / "configuracion_control.jl")

config = config.replace("verificar_fuentes, estado_inicio, años_control", "verificar_fuentes, estado_inicio, años_control, seleccionar_experimento,\n       configuracion_perfil, verificar_experimento")
config = config[:config.rfind("\nend")] + r'''

# Selecciona los perfiles preservados y la referencia aceptada de cada experimento.
function seleccionar_experimento(id::Symbol=:E1)
    id in (:E1, :E2) || throw(ArgumentError("Seleccione :E1 o :E2"))
    base = joinpath(@__DIR__, "experimentos")
    raiz = id == :E1 ? joinpath(base, "E1_inicio_2024") :
        joinpath(base, "E2_inicio_2016", "refinamientos", "malla_4", "run_20261127T230228745842Z")
    referencia = id == :E1 ? joinpath(raiz, "resultados", "run_20261127T191411799Z") :
        joinpath(raiz, "resultados")
    perfil = TOML.parsefile(joinpath(raiz, "configuracion", "perfil.toml"))
    return (id=id, raiz=raiz, perfil=perfil, referencia=referencia,
        subintervalos_por_año=id == :E1 ? 1 : 4,
        inicializacion=id == :E1 ? nothing :
            joinpath(raiz, "configuracion", "inicializacion", "control_anual.csv"))
end

# Verifica las entradas y las salidas congeladas antes de utilizarlas como referencia.
function verificar_experimento(seleccion)
    raiz = seleccion.raiz
    archivo = joinpath(raiz, "configuracion", "huellas_archivo.toml")
    if seleccion.id == :E1
        tablas = [TOML.parsefile(archivo)]
    else
        manifiesto = TOML.parsefile(joinpath(raiz, "manifiesto_ejecucion.toml"))
        manifiesto["accepted"] || error("La referencia E2 no está aceptada")
        tablas = [manifiesto["frozen_sources"],
            Dict("paths"=>manifiesto["result_paths"], "sha256"=>manifiesto["result_sha256"])]
        ajustes = TOML.parsefile(joinpath(raiz, "configuracion", "refinamiento.toml"))
        ajustes["subintervals_per_year"] == 4 || error("E2 requiere la malla 4 aceptada")
        bytes2hex(sha256(read(seleccion.inicializacion))) == ajustes["previous_controls_sha256"] ||
            error("La inicialización de E2 difiere de la malla 2 preservada")
    end
    # Recorre las tablas preservadas sin escribir en el archivo histórico.
    for tabla in tablas
        # Comprueba cada copia mediante su huella original.
        for (ruta, esperada) in zip(tabla["paths"], tabla["sha256"])
            lowercase(bytes2hex(sha256(read(joinpath(raiz, ruta)))) ) == lowercase(esperada) ||
                error("Cambió un archivo preservado: " * ruta)
        end
    end
    informe = TOML.parsefile(joinpath(seleccion.referencia, "validacion.toml"))
    informe["accepted"] && all(values(informe["checks"])) || error("La referencia no fue aceptada")
    return true
end

# Recupera todas las opciones científicas y numéricas del perfil original.
function configuracion_perfil(profile, entry)
    n, w = profile["numerical"], profile["weights"]
    pesos = (A_If=w["A_If"], A_Im=w["A_Im"], B=w["B"], A_L=w["A_L"], A_H=w["A_H"], A_C=w["A_C"])
    Symbol(n["disc_method"]) == :gauss_legendre_3 || error("Se requiere Gauss–Legendre de tres etapas")
    n["ipopt_bound_relax_factor"] == 0. || error("No se permite relajar las cotas")
    return ConfiguracionControl(año_inicio=profile["start_year"], año_terminal=profile["terminal_year"],
        c_max=profile["c_max"], T_v=profile["T_v"], pesos=pesos, esquema=Symbol(n["disc_method"]),
        backend_ad=Symbol(n["ad_backend"]), tolerancia_ipopt=n["ipopt_tol"],
        iteraciones_maximas=n["ipopt_max_iter"], fraccion_inicial=n["initial_control_fraction"],
        rtol_integracion=n["independent_rtol"], atol_integracion=n["independent_atol"],
        muestras_por_año=n["samples_per_year"], tolerancia_estado=n["state_tolerance"],
        tolerancia_no_negatividad=n["nonnegative_tolerance"], tolerancia_poblacion=n["population_tolerance"],
        tolerancia_costo_absoluta=n["absolute_cost_tolerance"], tolerancia_costo_relativa=n["relative_cost_tolerance"],
        instantanea=entry)
end

end
'''
write("configuracion_control.jl", config)

discretization = '''using SparseArrays, LinearAlgebra

# Conserva las interfaces numéricas de las versiones fijadas en Manifest.toml.
const CD = OptimalControl.CTDirect
const CM = OptimalControl.CTModels
const NM = CD.NLPModels
const AD = Base.get_extension(CD, :CTDirectExtADNLP).ADNLPModels

'''
discretization += block(main, "# Recupera un escalar", "# Calcula flujos")
discretization += block(main, "# Evalúa la trayectoria", "# Declara Mayer")
reduction = block(refined, "# Identifica los controles", "# Contrasta objetivo")
reduction = reduction.replace("    n = docp.dim_NLP_variables", "    n = docp.dim_NLP_variables\n    docp.time.steps % k == 0 || error(\"Malla anual incompleta\")\n    n_años = div(docp.time.steps, k)")
reduction = reduction.replace("zeros(Int,25)", "zeros(Int,n_años)").replace("== 25 ||", "== n_años ||").replace("exactamente 25 controles", "los controles anuales")
discretization += reduction
reconstruction = block(refined, "# Reconstruye una solución", "# Aplica todos los criterios")
reconstruction = reconstruction.replace("C.control_anual", "control_anual")
discretization += reconstruction
discretization += r'''
# Lee los controles y estados guardados conservando todos sus dígitos.
function leer_numeros(path)
    rows = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end] if !isempty(line)]
    return reduce(vcat, permutedims.(rows))
end

# Construye la misma malla y semilla de la ejecución original, sin llamar a Ipopt.
function preparar_discretizacion(ocp, data, cfg, seleccion)
    n = length(años_control(cfg))
    k = seleccion.subintervalos_por_año
    t0, tf = cfg.año_inicio-2016., cfg.año_terminal-2016.
    grid = k == 1 ? collect(t0:tf) : collect(range(t0, tf; length=n*k+1))
    U0 = seleccion.inicializacion === nothing ?
        [cfg.fraccion_inicial*limite_control(t,data,cfg) for t in grid[1:end-1]] :
        leer_numeros(seleccion.inicializacion)[:,2]
    length(U0) == n || error("Se requiere una tasa inicial por año")
    init = construir_inicializacion(U0, data, cfg)
    docp = CD.direct_transcription(ocp, :adnlp, :ipopt; time_grid=grid,
        disc_method=cfg.esquema, init=init, adnlp_backend=cfg.backend_ad)
    nlp, reduction = k == 1 ? (docp.nlp, nothing) : reducir_nlp(docp, k)
    return (docp=docp, nlp=nlp, reduction=reduction, grid=grid, init=init, U0=U0)
end

# Resuelve únicamente cuando el programa principal solicita optimizar de forma explícita.
function resolver_discretizado(ocp, data, cfg, seleccion)
    if seleccion.subintervalos_por_año == 1
        grid = collect((cfg.año_inicio-2016.):(cfg.año_terminal-2016.))
        U0 = [cfg.fraccion_inicial*limite_control(t,data,cfg) for t in grid[1:end-1]]
        init = construir_inicializacion(U0,data,cfg)
        sol = OptimalControl.solve(ocp,:adnlp,:ipopt;time_grid=grid,
            disc_method=cfg.esquema,init=init,adnlp_backend=cfg.backend_ad,
            tol=cfg.tolerancia_ipopt,max_iter=cfg.iteraciones_maximas,
            print_level=cfg.nivel_impresion,bound_relax_factor=0.)
        U = [escalar(OptimalControl.control(sol)(t)) for t in grid[1:end-1]]
        T = collect(OptimalControl.time_grid(sol))
        X = reduce(vcat,[permutedims(OptimalControl.state(sol)(t)) for t in T])
        return (solution=sol,U=U,T=T,X=X,stats=nothing,full=nothing,discretizacion=nothing)
    end
    disc = preparar_discretizacion(ocp,data,cfg,seleccion)
    stats = NLPModelsIpopt.ipopt(disc.nlp;tol=cfg.tolerancia_ipopt,
        max_iter=cfg.iteraciones_maximas,print_level=cfg.nivel_impresion,bound_relax_factor=0.)
    sol,U,full,T,X = reconstruir_solucion(disc.docp,stats,disc.reduction,cfg)
    return (solution=sol,U=U,T=T,X=X,stats=stats,full=full,discretizacion=disc)
end
'''
write("discretizacion_control.jl", discretization)

validation = block(main, "# Reintegra año por año", "# Evalúa la trayectoria")
validation += read(OLD / "pruebas/validar_solucion_control.jl")
extra = block(refined, "# Aplica todos los criterios", "# Registra todos los archivos")
extra = extra.replace("C.validar_solucion", "validar_solucion").replace("Q.indice_anual", "indice_anual").replace("Q.tasas_control", "tasas_control").replace("C.Tr4F0F1.COMPARTIMENTOS", "COMPARTIMENTOS")
extra = extra.replace("    requested = collect(range(0.,25.;length=25*k+1))", "    n = length(años_control(cfg))\n    t0, tf = cfg.año_inicio-2016., cfg.año_terminal-2016.\n    requested = collect(range(t0,tf;length=n*k+1))")
extra = extra.replace("1:25*k", "1:n*k").replace("year = 2016+div(i-1,k)", "year = cfg.año_inicio+div(i-1,k)").replace("for i in 1:24)", "for i in 1:(n-1))")
extra = extra.replace("length(U)==25", "length(U)==n").replace("length(unique(reduction.annual))==25", "length(unique(reduction.annual))==n").replace("length(T)==25*k+1", "length(T)==n*k+1").replace('"independent_annual_controls"] = 25', '"independent_annual_controls"] = n')
validation += extra
validation += r'''
# Aplica los criterios originales anuales o los criterios preservados de la malla refinada.
function validar_ejecucion(resultado, replay, data, cfg, seleccion)
    if seleccion.subintervalos_por_año == 1
        return validar_solucion(resultado.solution, resultado.U, replay, data, cfg)
    end
    disc = resultado.discretizacion
    validation, _, _ = validar_refinamiento(resultado.solution, resultado.U, resultado.full,
        resultado.T, resultado.X, replay, data, cfg, disc.docp, disc.reduction,
        seleccion.subintervalos_por_año)
    return validation
end
'''
write("validacion_control.jl", validation)
write("pruebas/validar_solucion_control.jl", '''# Conserva la ruta anterior sin duplicar las funciones del validador operativo.
include(joinpath(@__DIR__, "..", "validacion_control.jl"))
''')

results = block(main, "# Escribe tablas numéricas", "# Resuelve una única")
results = results.replace('"graficar_control.jl",joinpath("pruebas","validar_solucion_control.jl")', '"graficar_control.jl","discretizacion_control.jl","validacion_control.jl","resultados_control.jl"')
results += r'''
# Escribe un informe nuevo y rechaza la sobrescritura de cualquier archivo previo.
function escribir_toml(path, contenido)
    ispath(path) && error("Se rechaza sobrescribir " * path)
    open(path, "w") do io
        TOML.print(io, contenido; sorted=true)
    end
end

# Prepara rutas locales hacia las copias archivadas sin alterar sus números ni sus hashes.
function preparar_ejecucion(seleccion; optimizar=false, carpeta=nothing)
    verificar_experimento(seleccion)
    sello = Dates.format(Dates.now(Dates.UTC), "yyyymmddTHHMMSSsss") * "Z"
    nombre = (optimizar ? "run_" : "verificacion_") * string(seleccion.id) * "_" * sello
    folder = carpeta === nothing ? joinpath(@__DIR__, "resultados", nombre) : abspath(carpeta)
    protegida = normpath(joinpath(@__DIR__, "experimentos"))
    startswith(lowercase(normpath(folder)) * "\\", lowercase(protegida) * "\\") &&
        error("Las salidas nuevas no pueden guardarse dentro de experimentos")
    ispath(folder) && error("La carpeta de salida ya existe: " * folder)
    mkpath(folder)
    raw = TOML.parsefile(joinpath(seleccion.raiz,"configuracion","datos_control_f1_original.toml"))
    mapping = TOML.parsefile(joinpath(seleccion.raiz,"configuracion","rutas_fuentes.toml"))
    paths = Dict(a=>normpath(joinpath(seleccion.raiz,"configuracion",b))
        for (a,b) in zip(mapping["paths"],mapping["copies"]))
    raw["source_configuration"] = paths[raw["source_configuration"]]
    raw["source_history"] = paths[raw["source_history"]]
    raw["provenance"]["paths"] = [paths[p] for p in raw["provenance"]["paths"]]
    if haskey(raw,"state_2016_source")
        raw["state_2016_source"] = paths[raw["state_2016_source"]]
    end
    entry = joinpath(folder,"entrada_runtime.toml")
    escribir_toml(entry,raw)
    cfg = configuracion_perfil(seleccion.perfil,entry)
    data = cargar_datos(cfg)
    estado_inicio(data,cfg) == seleccion.perfil["state_initial"] || error("Condición inicial distinta del perfil")
    length(años_control(cfg)) == seleccion.perfil["annual_controls"] || error("Número de controles incorrecto")
    registrar_fuentes(folder,data,cfg)
    escribir_toml(joinpath(folder,"manifiesto_pre_ejecucion.toml"), Dict(
        "experiment"=>string(seleccion.id), "optimizer_requested"=>optimizar,
        "reference_results"=>seleccion.referencia, "subintervals_per_year"=>seleccion.subintervalos_por_año,
        "profile"=>seleccion.perfil, "julia_version"=>string(VERSION),
        "Project_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"..","Project.toml")))),
        "Manifest_sha256"=>bytes2hex(sha256(read(joinpath(@__DIR__,"..","Manifest.toml"))))))
    return (seleccion=seleccion, datos=data, cfg=cfg, folder=folder, optimizar=optimizar)
end

# Guarda la solución nueva y los detalles de la reducción sin tocar resultados históricos.
function guardar_ejecucion(contexto, resultado, replay, validation; generar_figuras=true)
    cfg, data, folder = contexto.cfg, contexto.datos, contexto.folder
    exportar_resultados(resultado.solution,resultado.U,replay,validation,data,cfg,folder)
    guardar_csv(joinpath(folder,"nodos_malla.csv"), ["t","year",String.(COMPARTIMENTOS)...,"z"],
        [(resultado.T[i],2016+resultado.T[i],resultado.X[i,:]...) for i in eachindex(resultado.T)])
    if resultado.stats !== nothing
        stats, disc = resultado.stats, resultado.discretizacion
        guardar_csv(joinpath(folder,"variables_nlp_reducido.csv"), ["index","value","lower","upper"],
            [(i,stats.solution[i],disc.nlp.meta.lvar[i],disc.nlp.meta.uvar[i]) for i in eachindex(stats.solution)])
        guardar_csv(joinpath(folder,"multiplicadores_restricciones.csv"), ["index","multiplier"],
            [(i,stats.multipliers[i]) for i in eachindex(stats.multipliers)])
        guardar_csv(joinpath(folder,"mapa_variables.csv"), ["full_index","reduced_index","control_year"],
            [(i,disc.reduction.map[i],disc.reduction.year_at[i]==0 ? 0 :
                cfg.año_inicio-1+disc.reduction.year_at[i]) for i in eachindex(resultado.full)])
    end
    validation["accepted"] && generar_figuras &&
        graficar_resultados(resultado.U,replay,validation,data,cfg,basename(folder))
    verificar_fuentes(data)
    verificar_experimento(contexto.seleccion)
    validation["accepted"] || error("La solución no fue aceptada: " * folder)
    return folder
end
'''
write("resultados_control.jl", results)

principal = '''module Tr4ControlDirecto

# 1. Dependencias, estados y control.
# Estados normalizados: Sf, Vf, If, L, H, Cf, Sm e Im; z acumula el costo.
# El control u es una tasa efectiva de vacunación femenina en año⁻¹, constante por año.
using OptimalControl, NLPModelsIpopt, OrdinaryDiffEq, TOML, SHA, Dates
include("f0_f1.jl")
using .Tr4F0F1
include("configuracion_control.jl")
using .Tr4Configuracion

export ConfiguracionControl, cargar_datos, construir_problema, resolver_control,
       seleccionar_experimento, flujos_nuevos, componentes_costo, dinamica_mayer,
       control_anual, reintegrar, validar_solucion

# 2. Parámetros, horizonte y condiciones iniciales.
# E1: 2024–2040, t ∈ [8,25], 17 tasas; CI del histórico F1 en t=8.
# E2: 2016–2040, t ∈ [0,25], 25 tasas; CI originales F1 de 2016.
# El instante terminal es el inicio de 2041 para incluir todo 2040.
# Los perfiles conservan pesos, tablas temporales, límites y tolerancias originales.

# 3. Flujos epidemiológicos penalizados.
'''
principal += block(main, "# Calcula flujos", "# Separa las seis")
principal += "# 4. Función de costo instantáneo.\n"
principal += block(main, "# Separa las seis", "# Agrega únicamente")
principal += "# 5. Dinámica aumentada de Mayer: x' = F0(t,x,p) + u F1(x), z' = costo.\n"
principal += block(main, "# Agrega únicamente", "# Reintegra año por año")
principal += "# 6. Declaración del problema de control óptimo.\n"
principal += block(main, "# Declara Mayer", 'include(joinpath("pruebas"')
principal += '''# Los auxiliares contienen infraestructura; las ecuaciones y el objetivo están arriba.
include("discretizacion_control.jl")
include("validacion_control.jl")
include("resultados_control.jl")
include("graficar_control.jl")

# 7. Método directo con malla original E1 o reducción anual exacta en E2.
# 8. Validación independiente y almacenamiento en una carpeta nueva.
# Verifica por defecto los controles aceptados; optimizar requiere una opción explícita.
function resolver_control(experimento::Symbol=:E1; optimizar=false, generar_figuras=true, carpeta=nothing)
    seleccion = seleccionar_experimento(experimento)
    contexto = preparar_ejecucion(seleccion; optimizar=optimizar, carpeta=carpeta)
    data, cfg = contexto.datos, contexto.cfg
    if !optimizar
        return validar_referencia(contexto)
    end
    problema = construir_problema(data,cfg)
    resultado = resolver_discretizado(problema,data,cfg,seleccion)
    replay = reintegrar(resultado.U,data,cfg)
    validation = validar_ejecucion(resultado,replay,data,cfg,seleccion)
    folder = guardar_ejecucion(contexto,resultado,replay,validation;generar_figuras=generar_figuras)
    return (solution=resultado.solution,U=resultado.U,replay=replay,validation=validation,folder=folder)
end

end # Módulo Tr4ControlDirecto.

# Selecciona explícitamente E1 o E2 y verifica sus resultados sin optimizar por defecto.
if abspath(PROGRAM_FILE) == @__FILE__
    all(a -> a in ("E1","E2","--optimizar"),ARGS) || error("Uso: tr4_control_directo.jl E1|E2 [--optimizar]")
    ids = filter(a -> a in ("E1","E2"),ARGS)
    length(ids) <= 1 || error("Seleccione un solo experimento")
    experimento = isempty(ids) ? :E1 : Symbol(only(ids))
    resultado = Tr4ControlDirecto.resolver_control(experimento;optimizar="--optimizar" in ARGS)
    println("Informe guardado en: ",resultado.folder)
end
'''
write("tr4_control_directo.jl", principal)

# Comprueba que el único campo epidemiológico conserva exactamente sus bytes anteriores.
assert hashlib.sha256((TR4 / "f0_f1.jl").read_bytes()).digest() == hashlib.sha256((OLD / "f0_f1.jl").read_bytes()).digest()
print("Bloques reorganizados; f0_f1.jl intacto.")
