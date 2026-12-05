# J3-E1: primera optimización con capacidad anual

El modelo físico conserva los ocho estados originales de Tr4, F1 seleccionado,
el estado inicial guardado de 2024 y el cierre demográfico diferenciado.
Los 17 controles anuales relativos permanecen en [-1,1], B3=6 y las tasas de
referencia son las mismas de J2-E1. No se incorporan edades ni elegibilidad.

## Configuración independiente

Las definiciones nuevas están en `Tr4/configuracion_control/J3/`:

- `configuracion_control.jl`: referencias reutilizadas, capacidad y tolerancias.
- `problema_optimo.jl`: campo Mayer con ocho estados físicos, costo z y Q_vac.
- `discretizacion_optimizacion.jl`: GL3, identificación de controles anuales,
  patrones dispersos y 17 desigualdades entre nodos.

El campo y los contadores canónicos de J2 se llaman directamente; no se editan
sus archivos. Las simulaciones añaden solo contadores diagnósticos para informar
eventos y costos. El problema de Mayer contiene diez componentes: x, z, Q_vac.

La capacidad física es `Q_vac(t_y+1)-Q_vac(t_y) <= w_y`. No hay saturación del
flujo, recorte del contador ni reinicios anuales. Q_vac comienza en cero en t=8.
La tolerancia absoluta 1e-8 se aplica exclusivamente a validación numérica;
nunca se suma a w_y dentro de las restricciones.

## Discretización y semillas

Se conserva GL3 y backend manual, Ipopt tol=1e-10, max_iter=1000 y
bound_relax_factor=0. El Jacobiano incluye las 17 filas lineales con coeficientes
-1 y +1 en los extremos anuales. Esas filas no añaden Hessiano propio; el
contador sí participa en las derivadas de las ecuaciones de colocación.

Las semillas se construyen resolviendo las etapas GL3 mediante Newton con
residual máximo 1e-13. Así se comprueba factibilidad del NLP completo antes de
Ipopt, además de la factibilidad de la política continua por reintegración.
Se resuelve desde la política J2 aceptada y desde cero. Se refinan los pasos de
integración manteniendo exactamente 17 controles independientes; la malla final
se repite desde la misma semilla para verificar reproducibilidad.

La aceptación mantiene tolerancias 1e-7 para estados y costo, y exige 1e-8 para
capacidad, contador y diferencias anuales en colocación y reintegración.
Se comprueba que el costo no supere 6.096341814132043 + 1e-7.
La estabilidad entre mallas e inicializaciones exige cambio máximo de controles
<=1e-6 y cambio de costo reintegrado <=1e-7. No se afirma optimalidad global.

## Ejecución desde Julia_ControlOptimo

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J3/E1_inicio_2024/ejecutar_validacion.jl
```

Después, pasar la carpeta de validación aceptada que imprime el comando anterior:

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J3/E1_inicio_2024/ejecutar_optimizacion.jl Tr4/experimentos/J3/E1_inicio_2024/validacion_previa/run_20261205T025025220Z
```

El segundo comando se detiene si falta una validación previa aceptada. Cada
ejecución utiliza una carpeta nueva y no sobrescribe resultados existentes.
Los candidatos de cada malla y de cada inicialización quedan separados.

La primera ejecución aceptada está en `resultados/run_20261205T025325007Z/`.
Se aceptaron dos pasos por año y 17 controles, con costo reintegrado
6.096341814132043, ninguna capacidad activa y cero violaciones de capacidad.
Las figuras de esa ejecución están en
`Tr4/figuras/J3/E1_inicio_2024/run_20261205T025325007Z/`.

## Salidas y preservación

Los resultados se guardan en `Tr4/experimentos/J3/E1_inicio_2024/resultados/`.
Las seis figuras se guardan únicamente en `Tr4/figuras/J3/E1_inicio_2024/`.
Todas tienen etiquetas en inglés y formatos PNG/PDF; estados y vacunaciones se
convierten a cantidades por 100000 habitantes de referencia solo al dibujarlas.
La función objetivo y las ecuaciones permanecen en su escala normalizada.

`control_y_capacidad_anual.csv` registra controles, tasas, vacunaciones anuales y
acumuladas, capacidad, holgura, utilización y multiplicadores. Las demás tablas
conservan contribuciones, eventos, comparaciones con controles fijos y J2,
variables, etapas, restricciones y registros nativos de Ipopt.

El inventario inicial protege 896 archivos existentes, incluidas las fuentes
externas F1. Los validadores previos de J2 se usan como funciones numéricas;
sus auditorías históricas de carpetas vacías no se ejecutan ni se modifican.
No se implementa J3-E2.

En VS Code, usar Ctrl+P y pegar la ruta completa de una figura PNG.
