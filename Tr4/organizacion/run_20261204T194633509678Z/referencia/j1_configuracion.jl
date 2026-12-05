module Tr4Configuracion

using TOML, SHA
using ..Tr4F0F1

export ConfiguracionControl, cargar_datos, tasas_control, parametros_control,
       indice_anual, limite_control, cobertura_a_tasa, tasa_a_cobertura,
       verificar_fuentes, estado_inicio, años_control, seleccionar_experimento,
       configuracion_perfil, verificar_experimento

# Los siguientes pesos son valores exploratorios utilizados únicamente para realizar las primeras pruebas numéricas del control óptimo. No provienen de una calibración estadística, estimación económica ni valoración clínica definitiva. Su influencia sobre la solución deberá evaluarse posteriormente mediante análisis de sensibilidad.
const PESOS_EXPLORATORIOS = (A_If=10.0, A_Im=10.0, B=6.0, A_L=3.0, A_H=3.0, A_C=1.0)

# Agrupa decisiones del adjunto y tolerancias numéricas explícitas, sin alterar F0 ni F1.
Base.@kwdef struct ConfiguracionControl
    año_inicio::Int = 2024
    año_terminal::Int = 2041  # Estado terminal al inicio de 2041: incluye todo 2040.
    c_max::Float64 = .99
    T_v::Float64 = 1.0
    pesos::NamedTuple = PESOS_EXPLORATORIOS
    esquema::Symbol = :gauss_legendre_3 # Tres etapas interiores y un control constante por año.
    backend_ad::Symbol = :manual # CTDirect aporta la estructura dispersa sin trazar isfinite del módulo validado.
    tolerancia_ipopt::Float64 = 1e-10
    iteraciones_maximas::Int = 1000
    nivel_impresion::Int = 5
    fraccion_inicial::Float64 = .25 # Inicialización numérica; no fija la cobertura óptima.
    rtol_integracion::Float64 = 1e-11
    atol_integracion::Float64 = 1e-13
    muestras_por_año::Int = 200 # Número par para la cuadratura Simpson independiente.
    tolerancia_estado::Float64 = 1e-7
    tolerancia_no_negatividad::Float64 = 1e-10
    tolerancia_poblacion::Float64 = 1e-9
    tolerancia_costo_absoluta::Float64 = 1e-7
    tolerancia_costo_relativa::Float64 = 1e-6
    instantanea::String = joinpath(@__DIR__,"pruebas","datos_control_f1.toml")
end

# Recupera las etiquetas de los años completos sobre los que se decide la vacunación.
años_control(cfg) = cfg.año_inicio:(cfg.año_terminal-1)

# Convierte una cobertura nominal en tasa efectiva; el peso aparece una sola vez.
cobertura_a_tasa(c,w,T_v=1.) = -log1p(-w*c)/T_v

# Recupera cobertura nominal a partir de la tasa efectiva, con estabilidad cerca de cero.
tasa_a_cobertura(u,w,T_v=1.) = -expm1(-T_v*u)/w

# Convierte tablas de datos a parámetros con nombres iguales a los de Python.
a_namedtuple(d) = (; (Symbol(k)=>v for (k,v) in d)...)

# Lee un CSV numérico original sin redondear ni renormalizar sus estados.
function leer_historia(path)
    lines = readlines(path)
    header = split(first(lines),',')
    rows = [parse.(Float64,split(line,',')) for line in lines[2:end] if !isempty(line)] # Filas guardadas.
    matrix = reduce(vcat,permutedims.(rows))
    indices = [findfirst(==(String(k)),header) for k in COMPARTIMENTOS] # Orden original de ocho estados.
    return (t=matrix[:,findfirst(==("t"),header)],x=matrix[:,indices])
end

# Comprueba huellas antes y después de las operaciones para proteger fuentes e historia.
function verificar_fuentes(data)
    paths, hashes = data.raw["provenance"]["paths"], data.raw["provenance"]["sha256"]
    # Recorre exclusivamente las fuentes originales registradas en la instantánea.
    for (path,expected) in zip(paths,hashes)
        bytes2hex(sha256(read(path))) == expected ||
            error("Cambió una fuente protegida: "*path)
    end
    return true
end

# Carga únicamente F1 recalibrado y conserva todos los datos necesarios para auditar su procedencia.
function cargar_datos(cfg=ConfiguracionControl())
    2016 <= cfg.año_inicio < cfg.año_terminal <= 2041 ||
        throw(ArgumentError("El intervalo debe usar años completos de las tablas 2016–2040"))
    0 < cfg.c_max < 1 && cfg.T_v > 0 ||
        throw(ArgumentError("Se requiere 0<c_max<1 y T_v positivo"))
    cfg.esquema in (:midpoint,:gauss_legendre_2,:gauss_legendre_3) ||
        throw(ArgumentError("Se requiere un esquema con control constante por intervalo"))
    cfg.muestras_por_año > 0 && iseven(cfg.muestras_por_año) ||
        throw(ArgumentError("Simpson requiere un número positivo y par de subintervalos"))
    raw = TOML.parsefile(cfg.instantanea)
    raw["schema_version"] == 1 || error("Esquema de datos desconocido")
    occursin("run_20261113_181039",raw["source_configuration"]) ||
        error("La fuente debe ser la recalibración F1 autorizada")
    segs = Tuple(SegmentoTr4(s["years"],
        [s["demographic"][i][j] for i in eachindex(s["years"]),j in 1:3],s["k_f"])
        # Recorre los dos segmentos conservando sus nodos históricos originales.
        for s in raw["historical_segments"]) # Proveedores copiados de la misma ejecución.
    history_provider = ProveedorSeleccionadoTr4(a_namedtuple(raw["theta"]),
                                               a_namedtuple(raw["conditioning"]),segs)
    history = leer_historia(raw["source_history"])
    data = (raw=raw,history=history,history_provider=history_provider,
            frozen=a_namedtuple(raw["frozen"]),conditioning=a_namedtuple(raw["conditioning"]),
            demographic=raw["demography"])
    verificar_fuentes(data)
    history.t[end] == 8. && history.x[end,:] == raw["state_2024"] ||
        error("x(8) no coincide exactamente con la última fila original")
    return data
end

# Selecciona el año por la convención derecha; el punto terminal pertenece al último intervalo.
function indice_anual(t,cfg)
    t0, tf = cfg.año_inicio-2016, cfg.año_terminal-2016
    t0 <= t <= tf || throw(DomainError(t,"Fuera del intervalo configurado"))
    return min(searchsortedlast(collect(t0:tf),t),length(años_control(cfg)))
end

# Obtiene el límite anual equivalente a la cobertura máxima especificada.
function limite_control(t,data,cfg)
    year = cfg.año_inicio+indice_anual(t,cfg)-1
    w = data.demographic[year-2016+1]["w_f"]
    return cobertura_a_tasa(cfg.c_max,w,cfg.T_v)
end

# Evalúa las tasas sin extrapolar la epidemiología central ni cambiar las constantes F1.
function tasas_control(t,data; annual_year=nothing)
    0 <= t <= 25 || throw(DomainError(t,"No hay tablas fuera de 2016–2040"))
    if t < 8 || (t == 8 && annual_year !== nothing && annual_year <= 2023)
        return parametros_seleccionados(t,data.history_provider;annual_year=annual_year)
    end
    # Fija el año del intervalo para conservar sus extremos durante la reintegración.
    year = annual_year === nothing ? min(2040,2016+searchsortedlast(0:25,t)-1) : annual_year
    2024 <= year <= 2040 || throw(ArgumentError("Año futuro fuera de las tablas disponibles"))
    i = year-2016+1
    j = min(i+1,length(data.demographic))
    fraction = clamp(t-(year-2016),0,1)
    a,b = data.demographic[i],data.demographic[j]
    df = a["J_df"]+fraction*(b["J_df"]-a["J_df"])
    dm = a["J_dm"]+fraction*(b["J_dm"]-a["J_dm"])
    d = a["J_d"]+fraction*(b["J_d"]-a["J_d"])
    f,c = data.frozen,data.conditioning
    return (A_f=zero(df),A_m=zero(dm),J_df=df,J_dm=dm,J_d=d,
            beta_f=f.beta_f,beta_m=f.beta_m,PL=f.PL,PH=f.PH,PrC=f.PrC,
            gamma_f=c.gamma_f,gamma_m=c.gamma_m,r_I=c.r_I,r_L=c.r_L,eV=c.eV,k_f=zero(df))
end

# Adapta el proveedor a la interfaz ya validada de la dinámica diferenciada.
function parametros_control(data;annual_year=nothing)
    proveedor = t -> tasas_control(t,data;annual_year=annual_year) # Conserva el calendario global.
    return ParametrosTr4(proveedor;modo_demografico=:constant_population_differentiated)
end

# Recupera el estado guardado de intervención o exige uno explícito si excede la historia disponible.
function estado_inicio(data,cfg;estado_explicito=nothing)
    if estado_explicito !== nothing
        length(estado_explicito) == 8 || error("Se requieren ocho estados")
        return copy(estado_explicito)
    end
    t0 = cfg.año_inicio-2016
    if t0 == 0
        haskey(data.raw,"state_2016") ||
            error("E2 requiere las CI recuperadas directamente de configuracion.json")
        x2016 = data.raw["state_2016"]
        x2016 == data.history.x[1,:] || error("Las CI F1 y la referencia histórica no coinciden")
        return copy(x2016) # No usa x(8) ni renormaliza las condiciones de 2016.
    end
    i = findfirst(==(t0),data.history.t)
    i === nothing && error("Este inicio requiere un estado explícito y una continuación previa definida")
    return copy(data.history.x[i,:]) # No renormaliza ni sustituye por las CI de 2016.
end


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
