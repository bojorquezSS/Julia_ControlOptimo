module Tr4CohortesElegibles

using LinearAlgebra

export Cohorte, inicial_uniforme, ingreso_Asf, programar_ingresos, evolucionar,
       masa_por_edad, matriz_reacciones, Ef, validar_subconjuntos

# Conserva la fecha de ingreso a los 15 años aunque cambie el estado epidemiológico.
struct Cohorte
    ingreso15::Float64
    x::Vector{Float64} # Etiquetas Sf, Vf, If, L, H, Cf; no son población adicional.
    # Rechaza cohortes con cantidades inválidas antes de utilizarlas en pruebas.
    function Cohorte(ingreso15, x)
        length(x)==6 && all(isfinite,x) && minimum(x)>=0 && isfinite(ingreso15) ||
            throw(ArgumentError("Se requieren seis cantidades no negativas y una fecha finita"))
        new(Float64(ingreso15),Float64.(x))
    end
end

# Suma exclusivamente las susceptibles de cohortes que todavía no cumplen 20 años.
function Ef(cohortes,t)
    return sum((c.x[1] for c in cohortes if c.ingreso15<=t<c.ingreso15+5);init=0.)
end

# Discretiza la uniformidad inicial dentro de las cinco edades sin asumir igualdad entre quinquenios.
function inicial_uniforme(jovenes,t0;subcohortes_por_edad::Int)
    length(jovenes)==6 && all(isfinite,jovenes) && minimum(jovenes)>=0 ||
        throw(ArgumentError("Indique explícitamente los seis totales epidemiológicos de 15–19 años"))
    subcohortes_por_edad>0 || throw(ArgumentError("La resolución debe ser positiva y explícita"))
    n = subcohortes_por_edad
    banco = Cohorte[]
    # Representa cada año de edad por nodos interiores; no vuelve a repartir cohortes posteriores.
    for edad in 0:4, j in 1:n
        transcurrido = edad+(j-.5)/n
        push!(banco,Cohorte(t0-transcurrido,jovenes./(5n)))
    end
    return banco
end

# Construye una entrada Asf de masa indicada, íntegramente susceptible y con edad 15.
ingreso_Asf(t,masa) = Cohorte(t,[masa,0.,0.,0.,0.,0.])

# Aproxima un ingreso continuo mediante cuadratura de nacimientos en tiempos interiores explícitos.
function programar_ingresos(Asf,a,b;subintervalos::Int)
    subintervalos>0 && isfinite(a) && isfinite(b) && a<b || throw(ArgumentError("Intervalo o resolución inválidos"))
    h = (b-a)/subintervalos
    entradas = Cohorte[]
    # Conserva la fecha representativa de cada entrada; su incertidumbre temporal es como máximo h/2.
    for i in 1:subintervalos
        t = a+(i-.5)*h
        push!(entradas,ingreso_Asf(t,Asf(t)*h)) # Cuadratura de punto medio; no se añade Asf otra vez.
    end
    return entradas
end

# Agrupa etiquetas por edad actual sin alterar su fecha de ingreso ni su estado clínico.
function masa_por_edad(cohortes,t)
    edades = zeros(5,6)
    # El límite derecho es abierto: una mujer de 20 años ya no pertenece a la población elegible.
    for c in cohortes
        if c.ingreso15<=t<c.ingreso15+5
            i = floor(Int,t-c.ingreso15)+1
            edades[i,:] .+= c.x
        end
    end
    return edades
end

# Construye las reacciones de las seis etiquetas con fuerza de infección común y pérdida explícita.
function matriz_reacciones(q,lambda_f,kf;perdida_noCC)
    rates = [lambda_f,kf,perdida_noCC,q.J_d,q.gamma_f,q.PL,q.PH,q.PrC,q.r_I,q.r_L]
    all(isfinite,rates) && minimum(rates)>=0 && 0<=q.eV<=1 || throw(ArgumentError("Tasas incompatibles con positividad"))
    M = zeros(6,6)
    M[1,1] = -(lambda_f+kf+perdida_noCC)
    M[2,1],M[3,1] = kf,lambda_f # Vacunación e infección conservan la edad de la cohorte.
    M[2,2] = -(lambda_f*(1-q.eV)+perdida_noCC)
    M[3,2] = lambda_f*(1-q.eV) # La infección en vacunadas queda etiquetada por edad.
    M[1,3],M[4,3] = q.gamma_f,q.PL
    M[3,3] = -(q.PL+q.gamma_f+perdida_noCC)
    M[3,4],M[5,4] = q.r_I,q.PH
    M[4,4] = -(q.r_I+q.PH+perdida_noCC)
    M[4,5],M[6,5] = q.r_L,q.PrC
    M[5,5] = -(q.r_L+q.PrC+perdida_noCC)
    M[6,6] = -q.J_d # CC conserva su mortalidad original y no recibe egreso a los 50.
    return M
end

# Evoluciona reacciones constantes entre eventos; reclasificar a los 20 no resta población al agregado.
function evolucionar(cohortes,t0,tf,M;ingresos=Cohorte[])
    isfinite(t0) && isfinite(tf) && t0<=tf && size(M)==(6,6) && all(isfinite,M) ||
        throw(ArgumentError("Intervalo o matriz inválidos"))
    all(c->c.ingreso15<=t0<c.ingreso15+5,cohortes) || throw(ArgumentError("El banco inicial contiene edades fuera de 15–19"))
    all(c->t0<=c.ingreso15<=tf,ingresos) || throw(ArgumentError("Entrada fuera del intervalo"))
    offdiag = M-Diagonal(diag(M))
    minimum(offdiag)>=0 || throw(ArgumentError("La matriz no conserva positividad"))
    banco = [Cohorte(c.ingreso15,c.x) for c in cohortes]
    entradas = sort(collect(ingresos);by=c->c.ingreso15)
    eventos = sort(unique(vcat([Float64(tf)],
        [c.ingreso15 for c in entradas],
        [c.ingreso15+5 for c in vcat(banco,entradas) if t0<=c.ingreso15+5<=tf])))
    salidas = NamedTuple[]
    t = Float64(t0)
    # Resuelve exactamente cada tramo de reacciones constantes y atiende nacimientos y cumpleaños.
    for siguiente in eventos
        P = exp(M*(siguiente-t))
        banco = [Cohorte(c.ingreso15,P*c.x) for c in banco]
        # Devuelve cada estado clínico al conjunto no elegible, conservando su masa en el total.
        for c in banco
            if c.ingreso15+5<=siguiente
                push!(salidas,(t=siguiente,x=copy(c.x),ingreso15=c.ingreso15))
            end
        end
        filter!(c->c.ingreso15+5>siguiente,banco)
        # Inserta una sola vez cada masa Asf, en su fecha representativa de ingreso.
        for c in entradas
            c.ingreso15==siguiente && push!(banco,Cohorte(c.ingreso15,c.x))
        end
        t = siguiente
    end
    return (cohortes=banco,salidas20=salidas)
end

# Comprueba todos los subconjuntos clínicos; Ef<=Sf por sí solo no controla las recuperaciones.
function validar_subconjuntos(total,jovenes;atol=0.)
    length(total)>=6 && length(jovenes)==6 || throw(ArgumentError("Dimensiones incorrectas"))
    return all(isfinite,total) && all(isfinite,jovenes) && minimum(total)>=-atol &&
        minimum(jovenes)>=-atol && maximum(jovenes-total[1:6])<=atol
end

include("extension_edades.jl")

end
