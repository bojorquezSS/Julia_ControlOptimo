module Tr4DatosQuinquenales
using TOML,SHA
include("cohortes.jl")
const K=Tr4CohortesElegibles
export leer_tablas,validar_tablas,poblaciones,mortalidades_brutas,candidatos_mortalidad,inicializar,balance_por_edad

# Valida dominio, unicidad, tipos, sumas y procedencia antes de permitir acceso a las tablas.
function validar_tablas(d;verificar_fuentes=true)
    d["schema_version"]==1 && d["anios"]==collect(2016:2040) || error("Dominio temporal desconocido")
    d["quinquenios"]==["$a-$(a+4)" for a in 15:5:45] || error("Quinquenios desconocidos")
    length(d["filas"])==350 && length(d["totales"])==50 || error("Tablas incompletas")
    claves=Set{Tuple{Int,String,String}}()
    # Comprueba todas las parejas de valores sin permitir duplicados ni conversiones silenciosas.
    for r in d["filas"]
        r["anio"] in d["anios"] && r["sexo"] in ("femenino","masculino") && r["quinquenio"] in d["quinquenios"] || error("Fila fuera de dominio")
        all(k->r[k] isa Integer && !(r[k] isa Bool) && r[k]>=0,("poblacion","defunciones")) || error("Valor no entero o negativo")
        key=(r["anio"],r["sexo"],r["quinquenio"])
        key in claves && error("Fila duplicada")
        push!(claves,key)
    end
    totales=Set{Tuple{Int,String}}()
    # Contrasta los subtotales originales con la suma de sus siete grupos.
    for r in d["totales"]
        key=(r["anio"],r["sexo"])
        key in totales && error("Subtotal duplicado")
        push!(totales,key)
        all(k->r[k] isa Integer && !(r[k] isa Bool) && r[k]>=0,("poblacion","defunciones")) || error("Subtotal inválido")
        selected=filter(x->x["anio"]==r["anio"] && x["sexo"]==r["sexo"],d["filas"])
        length(selected)==7 || error("Subtotal fuera de dominio")
        all(k->sum(x[k] for x in selected)==r[k],("poblacion","defunciones")) || error("Suma y subtotal diferentes")
    end
    if verificar_fuentes
        # Una modificación posterior de una fuente invalida la carga trazable de esta exportación.
        for (path,hash) in d["fuentes_sha256"]
            bytes2hex(sha256(read(path)))==hash || error("Cambió la fuente: "*path)
        end
    end
    return true
end

# Lee el artefacto reproducible; no importa Python ni copia valores dentro del código Julia.
function leer_tablas(path)
    d=TOML.parsefile(path)
    validar_tablas(d)
    return d
end

# Recupera los siete tamaños en el orden 15–19 hasta 45–49, sin normalizarlos.
function poblaciones(d,y,sexo="femenino")
    y in d["anios"] && sexo in ("femenino","masculino") || throw(ArgumentError("Año o sexo inválidos"))
    return [only(r["poblacion"] for r in d["filas"] if r["anio"]==y && r["sexo"]==sexo && r["quinquenio"]==g) for g in d["quinquenios"]]
end

# Calcula tasas brutas defunciones/población; no las identifica automáticamente con mortalidad sin CC.
function mortalidades_brutas(d,y,sexo="femenino")
    P=poblaciones(d,y,sexo)
    minimum(P)>0 || throw(DomainError(P,"No se define mortalidad con población nula"))
    D=[only(r["defunciones"] for r in d["filas"] if r["anio"]==y && r["sexo"]==sexo && r["quinquenio"]==g) for g in d["quinquenios"]]
    return D./P
end

# Presenta dos ajustes candidatos por CC, sin seleccionar ni aplicar ninguno al modelo.
function candidatos_mortalidad(d,y)
    P=poblaciones(d,y);m=mortalidades_brutas(d,y);media=sum(P.*m)/sum(P);mC=d["mC_F1"]
    return (bruta=m,media_bruta=media,resta_uniforme=m.-mC,
        reescala_proporcional=m.*((media-mC)/media),media_original_sin_CC=media-mC,
        requiere_decision=true)
end

# Reutiliza la inicialización completa previa, con datos reales y una hipótesis clínica explícita.
function inicializar(d,y,x,t0;subcohortes_por_edad,cc50_inicial)
    return K.inicializar_completo(x,poblaciones(d,y),t0;
        subcohortes_por_edad=subcohortes_por_edad,cc50_inicial=cc50_inicial)
end

# Descompone el defecto de balance con mortalidad etaria explícita, sin modificar Asf ni seleccionar una clausura.
function balance_por_edad(d,y,B,Cf,F50;mu_por_grupo,J_d)
    length(B)==7 && length(mu_por_grupo)==7 && minimum(B)>=0 && minimum(mu_por_grupo)>=0 || error("Datos de balance inválidos")
    P=poblaciones(d,y);Of=P[7]/(5sum(P));mu_original=candidatos_mortalidad(d,y).media_original_sin_CC
    Asf=(Of+mu_original)*sum(B)+J_d*Cf
    mortalidad=sum(mu_por_grupo.*B)
    diferencia_edad=Of*sum(B)-F50
    diferencia_mortalidad=mu_original*sum(B)-mortalidad
    return (Asf=Asf,Of=Of,mu_original=mu_original,mortalidad_etaria=mortalidad,
        diferencia_edad=diferencia_edad,diferencia_mortalidad=diferencia_mortalidad,
        dNf=diferencia_edad+diferencia_mortalidad,requiere_decision=true)
end
end
