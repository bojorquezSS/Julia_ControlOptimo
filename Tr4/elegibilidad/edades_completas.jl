module Tr4EdadesCompletas
using OrdinaryDiffEq, LinearAlgebra
include("acoplamiento_candidato.jl")
const A=Tr4AcoplamientoCandidato
const K=A.Tr4CohortesElegibles
export simular_diagnostico, retirar_50, balance_continuo, A, K

# Reclasifica CC a 50+ y retira los otros cinco estados; no vuelve a aplicar Of como mortalidad.
function retirar_50(banco,cc50,t)
    restantes=K.Cohorte[];salida=zeros(5);nuevo=cc50
    # Los cumpleaños se atienden en tiempo continuo, incluida cualquier fracción de año calendario.
    for c in banco
        if c.ingreso15+35<=t+8eps(max(1.,abs(t)))
            salida.+=c.x[1:5];nuevo+=c.x[6]
        else
            push!(restantes,c)
        end
    end
    return (cohortes=restantes,cc50=nuevo,salida50=salida)
end

# Expone el defecto de la clausura original frente al flujo etario real, sin corregirlo artificialmente.
function balance_continuo(x,q,Of,F50)
    Asf=A.Asf(x,q)
    return (Asf=Asf,egreso_original=Of*(sum(x[1:6])-x[6]),egreso_etario=F50,
        derivada_poblacion=Of*(sum(x[1:6])-x[6])-F50)
end

# Simula solo políticas fijas de diagnóstico, con Asf original y un registro explícito de su defecto poblacional.
function simular_diagnostico(banco,cc50,machos,t0,tf,q,cfg;mu,Of,kf,subpasos_por_ano::Int,rtol=1e-11,atol=1e-13)
    cfg.kf_max===nothing && throw(ArgumentError("Declare una tasa máxima finita de diagnóstico"))
    isfinite(mu) && mu>=0 && isfinite(Of) && Of>=0 && abs(q.J_df-Of-mu)<=1e-12 || throw(ArgumentError("J_df debe descomponerse como Of+mu"))
    tf>t0 && subpasos_por_ano>0 || throw(ArgumentError("Intervalo o resolución inválidos"))
    all(c->c.ingreso15<=t0<c.ingreso15+35,banco) || throw(ArgumentError("Edades iniciales fuera del dominio"))
    banco=[K.Cohorte(c.ingreso15,c.x) for c in banco]
    cc=Float64(cc50);male=Float64.(machos);t=Float64(t0)
    inicial=K.agregado_completo(banco,cc,male);N0=sum(inicial[1:6])
    ledger=zeros(4);salidas=zeros(5);filas=NamedTuple[];error_balance=0.;minimo=minimum(inicial)
    # Alterna integración de reacciones con cumpleaños; los cambios anuales de control son eventos separados.
    while t<tf-8eps(max(1.,abs(tf)))
        fechas=[c.ingreso15+a for c in banco for a in 1:35 if c.ingreso15+a>t+8eps(max(1.,abs(t)))]
        b=min(tf,t+1/subpasos_por_ano,floor(t)+1,minimum(fechas;init=Inf))
        k=kf(t)
        isfinite(k) && 0<=k<=cfg.kf_max || throw(ArgumentError("Política fuera de la tasa finita declarada"))
        # El nuevo intervalo integra Asf continuo en una cohorte receptora; la fecha representativa tiene error <=paso.
        push!(banco,K.ingreso_Asf(t,0.));n=length(banco)
        z0=vcat(reduce(vcat,[c.x for c in banco]),cc,male,ledger)
        activos=[K.elegible(c,(t+b)/2,cfg) for c in banco]
        # Integra los mismos mecanismos clínicos y conserva los dos estados masculinos originales.
        rhs=function(z,_,tau)
            Y=reshape(view(z,1:6n),6,n);C50=z[6n+1];m=z[6n+2:6n+3]
            x=vcat(vec(sum(Y;dims=2)),m);x[6]+=C50
            lambda=q.beta_f*x[8]/max(sum(m),eps(Float64))
            dy=zeros(6,n);flujo=0.
            # Cada reacción conserva la cohorte, también en infección de vacunadas y recuperación.
            for i in 1:n
                ki=activos[i] ? k : 0.
                dy[:,i].=K.matriz_reacciones(q,lambda,ki;perdida_noCC=mu)*Y[:,i]
                flujo+=ki*Y[1,i]
            end
            Asf=A.Asf(x,q);dy[1,end]+=Asf
            p=A.Tr4F0F1.ParametrosTr4(q;modo_demografico=:constant_population_differentiated)
            dm=A.Tr4F0F1.F0(tau,x,p)[7:8]
            muerte=mu*(sum(x[1:6])-x[6])+q.J_d*x[6]
            return vcat(vec(dy),-q.J_d*C50,dm,Of*(sum(x[1:6])-x[6]),Asf,muerte,flujo)
        end
        sol=solve(ODEProblem(rhs,z0,(t,b)),Vern9(lazy=false);reltol=rtol,abstol=atol,save_everystep=true)
        occursin("Success",string(sol.retcode)) || error("Falló la integración de diagnóstico")
        minimo=min(minimo,minimum(minimum(z[1:6n+3]) for z in sol.u))
        minimo>=-1e-10 || error("Estado negativo; no se recorta ni renormaliza")
        z=sol.u[end]
        banco=[K.Cohorte(banco[i].ingreso15,z[6(i-1)+1:6i]) for i in 1:n]
        cc=z[6n+1];male=z[6n+2:6n+3];ledger=z[6n+4:6n+7]
        fin=retirar_50(banco,cc,b);banco=fin.cohortes;cc=fin.cc50;salidas.+=fin.salida50
        x=K.agregado_completo(banco,cc,male)
        E=sum((c.x[1] for c in banco if K.elegible(c,b,cfg));init=0.)
        defecto=ledger[1]-sum(salidas)
        error_balance=max(error_balance,abs(sum(x[1:6])-N0-defecto))
        push!(filas,(t=b,Nf=sum(x[1:6]),Sf=x[1],Ef=E,Cf=x[6],CC50=cc,
            egreso50=sum(salidas),egreso50_original_integrado=ledger[1],defecto_clausura=defecto,
            vacunaciones=ledger[4],error_balance=error_balance))
        t=b
    end
    return (cohortes=banco,cc50=cc,machos=male,filas=filas,error_balance=error_balance,
        minimo=minimo,estado=K.agregado_completo(banco,cc,male),salidas50=salidas,
        conserva_Nf_original=abs(last(filas).defecto_clausura)<=1e-9,
        formulacion_definitiva=false,optimizer_used=false)
end
end
