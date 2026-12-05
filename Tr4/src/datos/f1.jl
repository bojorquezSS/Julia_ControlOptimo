module Tr4DatosF1

using TOML, SHA

export cargar_datos, leer_historia, verificar_fuentes, tasas_control, parametros_control,
    estado_inicio, años_control, indice_anual, horizonte, cargar_coberturas,
    referencia_cobertura, cobertura_a_tasa, tasa_a_cobertura, a_namedtuple

# Convierte tablas preservadas sin cambiar nombres, valores ni tipos de parametros.
function a_namedtuple(d)
    # Conserva el orden de iteracion del diccionario original.
    return (; (Symbol(k) => v for (k, v) in d)...)
end

# Recupera el calendario del llamador sin seleccionar problema ni horizonte por defecto.
function años_control(cfg)
    return cfg.año_inicio:(cfg.año_terminal - 1)
end

# Expone el horizonte en años desde 2016; año_terminal es el inicio del año posterior al ultimo control.
function horizonte(cfg)
    return (t0=cfg.año_inicio - 2016.0, tf=cfg.año_terminal - 2016.0,
        años=años_control(cfg), controles=length(años_control(cfg)))
end

# Convierte cobertura nominal a tasa efectiva; aplica la ponderacion exactamente una vez.
function cobertura_a_tasa(c, w, T_v=1.0)
    return -log1p(-w*c)/T_v
end

# Recupera cobertura nominal con la misma expresion estable utilizada anteriormente por J1.
function tasa_a_cobertura(u, w, T_v=1.0)
    return -expm1(-T_v*u)/w
end

# Lee los ocho estados originales sin renormalizacion y con el orden aportado por f0_f1.jl.
function leer_historia(path, compartimentos)
    lines = readlines(path)
    header = split(first(lines), ',')
    # Conserva todas las filas y los digitos del CSV original.
    rows = [parse.(Float64, split(line, ',')) for line in lines[2:end] if !isempty(line)]
    matrix = reduce(vcat, permutedims.(rows))
    # Identifica columnas por los nombres del campo epidemiologico existente.
    indices = [findfirst(==(String(k)), header) for k in compartimentos]
    return (t=matrix[:, findfirst(==("t"), header)], x=matrix[:, indices])
end

# Verifica las fuentes exactas declaradas por la instantanea que ha elegido el llamador.
function verificar_fuentes(data)
    paths, hashes = data.raw["provenance"]["paths"], data.raw["provenance"]["sha256"]
    # No sustituye rutas ni actualiza huellas para aceptar cambios en las fuentes.
    for (path, expected) in zip(paths, hashes)
        bytes2hex(sha256(read(path))) == expected || error("Cambió una fuente protegida: " * path)
    end
    return true
end

# Carga F1 desde la ruta explicita del adaptador y conserva la identidad de los tipos del modelo.
# modelo es el modulo Tr4F0F1 ya cargado por el consumidor; no se incluyen ni duplican sus ecuaciones.
function cargar_datos(cfg, modelo)
    2016 <= cfg.año_inicio < cfg.año_terminal <= 2041 ||
        throw(ArgumentError("El intervalo debe usar años completos de las tablas 2016–2040"))
    raw = TOML.parsefile(cfg.instantanea)
    raw["schema_version"] == 1 || error("Esquema de datos desconocido")
    occursin("run_20261113_181039", raw["source_configuration"]) ||
        error("La fuente debe ser la recalibración F1 autorizada")
    # Construye los mismos dos segmentos historicos utilizando los tipos fisicos originales.
    segs = Tuple(modelo.SegmentoTr4(s["years"],
        [s["demographic"][i][j] for i in eachindex(s["years"]), j in 1:3], s["k_f"])
        for s in raw["historical_segments"])
    history_provider = modelo.ProveedorSeleccionadoTr4(a_namedtuple(raw["theta"]),
        a_namedtuple(raw["conditioning"]), segs)
    history = leer_historia(raw["source_history"], modelo.COMPARTIMENTOS)
    data = (raw=raw, history=history, history_provider=history_provider,
        frozen=a_namedtuple(raw["frozen"]), conditioning=a_namedtuple(raw["conditioning"]),
        demographic=raw["demography"])
    verificar_fuentes(data)
    history.t[end] == 8.0 && history.x[end, :] == raw["state_2024"] ||
        error("x(8) no coincide exactamente con la última fila original")
    return data
end

# Selecciona el intervalo por la derecha; el terminal permanece en el ultimo año de control.
function indice_anual(t, cfg)
    t0, tf = cfg.año_inicio - 2016, cfg.año_terminal - 2016
    t0 <= t <= tf || throw(DomainError(t, "Fuera del intervalo configurado"))
    return min(searchsortedlast(collect(t0:tf), t), length(años_control(cfg)))
end

# Conserva literalmente las ramas temporales F1 y la interpolacion demografica futura.
function tasas_control(t, data, modelo; annual_year=nothing)
    0 <= t <= 25 || throw(DomainError(t, "No hay tablas fuera de 2016–2040"))
    if t < 8 || (t == 8 && annual_year !== nothing && annual_year <= 2023)
        return modelo.parametros_seleccionados(t, data.history_provider; annual_year=annual_year)
    end
    year = annual_year === nothing ? min(2040, 2016 + searchsortedlast(0:25, t) - 1) : annual_year
    2024 <= year <= 2040 || throw(ArgumentError("Año futuro fuera de las tablas disponibles"))
    i = year - 2016 + 1
    j = min(i + 1, length(data.demographic))
    fraction = clamp(t - (year - 2016), 0, 1)
    a, b = data.demographic[i], data.demographic[j]
    df = a["J_df"] + fraction*(b["J_df"] - a["J_df"])
    dm = a["J_dm"] + fraction*(b["J_dm"] - a["J_dm"])
    d = a["J_d"] + fraction*(b["J_d"] - a["J_d"])
    f, c = data.frozen, data.conditioning
    return (A_f=zero(df), A_m=zero(dm), J_df=df, J_dm=dm, J_d=d,
        beta_f=f.beta_f, beta_m=f.beta_m, PL=f.PL, PH=f.PH, PrC=f.PrC,
        gamma_f=c.gamma_f, gamma_m=c.gamma_m, r_I=c.r_I, r_L=c.r_L, eV=c.eV, k_f=zero(df))
end

# Adapta el proveedor comun al tipo validado del consumidor y al cierre demografico existente.
function parametros_control(data, modelo; annual_year=nothing)
    proveedor = t -> tasas_control(t, data, modelo; annual_year=annual_year)
    return modelo.ParametrosTr4(proveedor; modo_demografico=:constant_population_differentiated)
end

# Recupera la CI del horizonte; consultar state_2024 nunca impone una condicion intermedia en E2.
function estado_inicio(data, cfg; estado_explicito=nothing)
    if estado_explicito !== nothing
        length(estado_explicito) == 8 || error("Se requieren ocho estados")
        return copy(estado_explicito)
    end
    t0 = cfg.año_inicio - 2016
    if t0 == 0
        haskey(data.raw, "state_2016") ||
            error("E2 requiere las CI recuperadas directamente de configuracion.json")
        x2016 = data.raw["state_2016"]
        x2016 == data.history.x[1, :] || error("Las CI F1 y la referencia histórica no coinciden")
        return copy(x2016)
    end
    i = findfirst(==(t0), data.history.t)
    i === nothing && error("Este inicio requiere un estado explícito y una continuación previa definida")
    return copy(data.history.x[i, :])
end

# Carga las ocho coberturas historicas desde la fuente protegida, sin recortar el 99.21 % de 2017.
function cargar_coberturas(data)
    path = only(filter(p -> basename(p) == "vacunacion_anual.csv", data.raw["provenance"]["paths"]))
    lines = readlines(path)
    header = split(first(lines), ',')
    covers = Dict{Int,Dict{String,Float64}}()
    # Mantiene todos los campos originales; las coberturas no se interpolan ni se vuelven a ponderar.
    for line in lines[2:end]
        row = parse.(Float64, split(line, ','))
        covers[Int(row[1])] = Dict(String(key) => value for (key, value) in zip(header, row))
    end
    return covers
end

# Convierte la cobertura elegida por el problema; el proveedor no decide referencias futuras ni cotas.
# verificar_peso_guardado conserva la comprobacion adicional de las referencias futuras originales.
function referencia_cobertura(year::Integer, data, c; verificar_peso_guardado=false)
    row = data.demographic[year - 2016 + 1]
    w = row["P15_19_f"] / row["P15_49_f"]
    if verificar_peso_guardado
        0 < w < 1 && isfinite(w) || error("Peso poblacional inválido")
        w == row["w_f"] || error("El cociente poblacional difiere del peso preservado")
    else
        0 < w < 1 && 0 <= c <= 1 || error("Cobertura o peso inválido")
    end
    weighted = c*w
    return (c_nominal=c, w=w, c_ponderada=weighted, T_v=1.0, k_ref=-log1p(-weighted))
end

end # module Tr4DatosF1
