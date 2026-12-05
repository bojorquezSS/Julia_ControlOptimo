# Conserva las decisiones científicas de J2; solo añade capacidad anual y su criterio numérico.
const ANIOS = 2024:2040
const PESOS = FIJOS.PESOS
const B3 = FIJOS.B2
const TOL_CAPACIDAD = 1e-8
const TOL_COSTO = 1e-7
const TOL_ESTADO = 1e-7
const COSTO_J2_FACTIBLE = 6.096341814132043
const OPCIONES = FIJOS.OPCIONES
const referencia_anual = FIJOS.referencia_anual
const tasa_aplicada = FIJOS.tasa_aplicada

# Recupera el límite físico sin añadir tolerancias ni volver a ponderar la vacunación.
capacidad_anual(year, data) = referencia_anual(year, data).w

# Recupera los diecisiete controles aceptados de J2, con la precisión completa del CSV original.
function controles_j2()
    rows = split.(readlines(joinpath(RESULTADOS_J2, "control_anual.csv")), ',')
    index = findfirst(==("u_f"), first(rows))
    U = [parse(Float64, row[index]) for row in rows[2:end]]
    return FIJOS.validar_controles(U)
end
