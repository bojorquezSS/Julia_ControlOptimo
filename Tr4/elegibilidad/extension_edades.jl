export ConfiguracionEdades, tasa_cobertura, configuracion_experimento,
       inicializar_completo, elegible, agregado_completo, pendientes_quinquenios

# Separa la elegibilidad, la cobertura teórica y el límite finito de tasa, sin tocar el optimizador.
struct ConfiguracionEdades
    edades_elegibles::Vector{Int}
    c_max::Float64
    T_v::Float64
    kf_max::Union{Nothing,Float64}
    # Valida parámetros independientes; una cobertura de uno no determina una tasa finita.
    function ConfiguracionEdades(;edades_elegibles=15:19,c_max=1.,T_v=1.,kf_max=nothing)
        edades=sort(unique(collect(edades_elegibles)))
        all(a->a isa Integer && 15<=a<=49,edades) || throw(ArgumentError("Edades fuera de 15–49"))
        isfinite(c_max) && 0<=c_max<=1 && isfinite(T_v) && T_v>0 || throw(ArgumentError("Cobertura o duración inválidas"))
        kf_max===nothing || (isfinite(kf_max) && kf_max>=0) || throw(ArgumentError("kf_max debe ser finito"))
        new(Int.(edades),Float64(c_max),Float64(T_v),kf_max===nothing ? nothing : Float64(kf_max))
    end
end

# Convierte únicamente coberturas menores que uno; el 100 % exacto requiere una tasa infinita.
function tasa_cobertura(c,T_v=1.)
    isfinite(c) && 0<=c<1 && isfinite(T_v) && T_v>0 ||
        throw(DomainError(c,"Se requiere 0<=c<1; c=1 no tiene tasa continua finita"))
    return -log1p(-c)/T_v
end

# Reserva configuraciones J1 de E3/E4 con 15–19, sin fijar una tasa nueva ni habilitar optimizaciones.
function configuracion_experimento(id::Symbol)
    id in (:E3,:E4) || throw(ArgumentError("Seleccione E3 o E4"))
    return (id=id,inicio=id==:E3 ? 2024 : 2016,terminal=2041,
        controles=id==:E3 ? 17 : 25,config=ConfiguracionEdades(),familia=:J1,
        limites_optimizador_modificados=false,restriccion_acumulada_anual=false,listo_para_optimizar=false)
end

# Determina la pertenencia por edad actual, independientemente del intervalo seguido por el modelo.
elegible(c::Cohorte,t,cfg::ConfiguracionEdades) =
    c.ingreso15<=t<c.ingreso15+35 && floor(Int,15+t-c.ingreso15) in cfg.edades_elegibles

# Exige los siete tamaños reales; no infiere los cinco quinquenios ausentes repartiendo un remanente.
pendientes_quinquenios(datos) = [a for a in 15:5:45 if !haskey(datos,a)]

# Distribuye los estados por quinquenios distintos y edades uniformes bajo independencia clínica inicial explícita.
function inicializar_completo(x,poblaciones,t0;subcohortes_por_edad::Int,cc50_inicial)
    length(x)==6 && all(isfinite,x) && minimum(x)>=0 || throw(ArgumentError("Se requieren seis estados femeninos"))
    length(poblaciones)==7 && all(isfinite,poblaciones) && minimum(poblaciones)>0 ||
        throw(ArgumentError("Se requieren los siete tamaños quinquenales positivos de CONAPO"))
    subcohortes_por_edad>0 && 0<=cc50_inicial<=x[6] || throw(ArgumentError("Resolución o CC50 inicial inválidos"))
    base=Float64.(x);base[6]-=cc50_inicial
    banco=Cohorte[];n=subcohortes_por_edad
    # Conserva los tamaños relativos dados; solo se adopta uniformidad dentro de cada quinquenio.
    for g in 1:7,a in 0:4,j in 1:n
        edad=15+5(g-1)+a+(j-.5)/n
        push!(banco,Cohorte(t0-(edad-15),base.*(poblaciones[g]/sum(poblaciones)/(5n))))
    end
    return (cohortes=banco,cc50=Float64(cc50_inicial),hipotesis=:independencia_inicial_edad_estado)
end

# Obtiene los ocho estados físicos a partir de subdivisiones; CC50 se cuenta una sola vez.
function agregado_completo(banco,cc50,machos)
    x=zeros(8)
    # Suma cohortes físicas, sin volver a añadir Ef ni etiquetas redundantes.
    for c in banco
        x[1:6].+=c.x
    end
    x[6]+=cc50;x[7:8].=machos
    return x
end
