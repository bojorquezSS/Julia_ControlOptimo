module Tr4AcoplamientoCandidato

include(joinpath(@__DIR__,"..","f0_f1.jl"))
include("cohortes.jl")
using .Tr4F0F1
using .Tr4CohortesElegibles

export derivadas_candidatas, diagnosticar_frontera, Asf, Tr4F0F1, Tr4CohortesElegibles

# Conserva literalmente el ingreso de reemplazo del modo diferenciado de Tr4.
function Asf(x,q)
    return q.J_df*(sum(x[1:6])-x[6])+q.J_d*x[6]
end

# Evalúa reacciones y una frontera de edad suministrada; no constituye una formulación definitiva E3/E4.
function derivadas_candidatas(t,x,jovenes,kf,p;mortalidad_noCC,salida20=zeros(6))
    p.modo_demografico===:constant_population_differentiated || throw(ArgumentError("Se requiere la demografía diferenciada original"))
    validar_subconjuntos(x,jovenes;atol=1e-10) || throw(ArgumentError("Las etiquetas exceden los estados agregados"))
    length(salida20)==6 && all(isfinite,salida20) && minimum(salida20)>=-1e-10 ||
        throw(ArgumentError("La frontera de edad debe aportar seis flujos no negativos"))
    q = tasas_en(t,p)
    lambda_f = q.beta_f*x[8]/max(x[7]+x[8],eps(Float64))
    entrada = Asf(x,q)
    flujo = kf*jovenes[1]
    M = matriz_reacciones(q,lambda_f,kf;perdida_noCC=mortalidad_noCC)
    dx = F0(t,x,p)
    dx[1] -= flujo
    dx[2] += flujo # La misma transferencia entre Sf y Vf; no cambia el total femenino.
    dy = M*jovenes
    dy[1] += entrada # Etiqueta la misma entrada Asf; dy no se suma al total poblacional.
    dy .-= salida20 # Cumplir 20 solo retira etiquetas; el agregado dx permanece intacto.
    return (dx=dx,dy=dy,Asf=entrada,q_vac=flujo,
        margen_derivada=dx[1:6]-dy,salida20=copy(salida20),nota="Candidato con frontera suministrada; solo pruebas")
end

# Detecta si la mortalidad proporcional puede sacar las etiquetas del agregado en una frontera.
function diagnosticar_frontera(t,x,jovenes,kf,p;mortalidad_noCC,salida20=zeros(6),atol=1e-10)
    d = derivadas_candidatas(t,x,jovenes,kf,p;mortalidad_noCC=mortalidad_noCC,salida20=salida20)
    margen = x[1:6]-jovenes
    riesgo = [i for i in 1:6 if margen[i]<=atol && d.margen_derivada[i]<-atol]
    return (frontera_local_admisible=isempty(riesgo),cierre_global_certificado=false,
        indices_en_riesgo=riesgo,derivada_margen=d.margen_derivada,decision_pendiente=true)
end

end
