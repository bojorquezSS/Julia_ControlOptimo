# J3-E2: control anual con capacidad, 2016–2040

Este experimento conserva F1 seleccionado, sus condiciones iniciales de 2016,
los ocho estados originales y el cierre `constant_population_differentiated`.
No impone el estado histórico de 2024 como condición intermedia. B3 permanece
en 6 y existen exactamente 25 controles relativos en [-1,1].

## Reutilización

`j3_e2.jl` carga los módulos anteriores exclusivamente como bibliotecas.
Reutiliza sin cambios el campo Mayer y el paso GL3 canónicos de
`Tr4/configuracion_control/J3/`, así como las opciones nativas de Ipopt.
Reutiliza los exportadores y las comprobaciones de derivadas de J3-E1.
Las funciones con índices fijados a E1 se adaptan en `transcripcion_e2.jl`.
Todos los archivos nuevos permanecen en esta carpeta o en sus figuras.

Los datos, referencias históricas y proveedores temporales proceden de J2-E2.
El año del proveedor se pasa explícitamente al campo canónico de J3, incluso en
los cierres de 2021 y 2023. El 99.21 % de 2017 se conserva, con un solo peso.
La vacunación mantiene el flujo agregado `(1+u)*k_ref*Sf`.

El problema Mayer tiene diez componentes: ocho estados físicos, costo z y el
contador Q_vac. Los contadores adicionales de las simulaciones son diagnósticos.
Q_vac comienza en cero en 2016 y nunca se reinicia en las fronteras anuales.
Las 25 capacidades son diferencias de nodos consecutivos anuales <=w_y.
No hay saturación del flujo ni recorte de los contadores.

## Factibilidad y ejecución

La política J2-E2 sigue aceptada para su problema original, pero incumple la
capacidad de 2016. Solo se evalúa como diagnóstico y referencia de comparación;
nunca se entrega a Ipopt como inicialización factible de J3.
La semilla principal es el vector de 25 ceros y se valida antes de cada solución.

Desde la raíz `Julia_ControlOptimo`:

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J3/E2_inicio_2016/ejecutar_validacion.jl
```

Después se pasa la carpeta de validación aceptada impresa por el comando anterior:

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J3/E2_inicio_2016/ejecutar_optimizacion.jl Tr4/experimentos/J3/E2_inicio_2016/validacion_previa/run_20261205T033632956Z
```

Cada ejecución utiliza una carpeta nueva. Las pruebas previas conservan por
separado la validez epidemiológica y la factibilidad de capacidad de cada política.

## Criterios numéricos

Se utilizan GL3, backend manual, Ipopt tol=1e-10, max_iter=1000 y
bound_relax_factor=0. Las etapas iniciales GL3 se calculan mediante el paso
Newton canónico, con residual máximo 1e-13, sin optimizar controles.

Se empieza con cuatro pasos por año (100 intervalos) y se contrasta con ocho
(200 intervalos), manteniendo 25 controles. Solo se llega a dieciséis pasos si
los anteriores no satisfacen los criterios de convergencia y reintegración.
Todas las mallas se inicializan desde cero; la final se repite desde la misma
semilla para verificar reproducibilidad.

Las tolerancias son 1e-7 para estados y costo, y 1e-8 normalizado para capacidad,
contador y diferencias anuales. La tolerancia no se suma al límite físico w_y.
La estabilidad entre mallas exige cambio máximo de controles <=1e-6 y de costo
reintegrado <=1e-7. El costo se compara con la referencia factible
10.897610173031676; no se utiliza el costo J2 como una cota de factibilidad.
No se afirma optimalidad global ni se analiza sensibilidad de B3.

Se contrastan Vern9, Tsit5 con proveedor archivado y Simpson con 400/800
subdivisiones por año. Los archivos registran holguras, multiplicadores,
complementariedad, continuidad, no negatividad y conservación poblacional.

## Resultados y figuras

Las ejecuciones están en `validacion_previa/` y `resultados/`, por separado.
`comparacion_control_J2_J3.csv` conserva los 25 controles, tasas, diferencias,
vacunaciones y capacidades de ambos problemas. `estados_2024.csv` registra el
estado endógeno de cada política. La factibilidad J3 se guarda explícitamente.

Las seis figuras PNG/PDF se guardan exclusivamente en
`Tr4/figuras/J3/E2_inicio_2016/`. Usan etiquetas en inglés y estados y vacunaciones
por 100000 habitantes de referencia del sexo correspondiente. La conversión se
limita a presentación: las ecuaciones y el objetivo siguen normalizados.
Los años con capacidad activa se marcan en la sexta figura.

El inventario inicial protege los 960 archivos anteriores, incluidas las fuentes
externas F1, J1, J2, J3-E1 y la configuración canónica de J3.
En VS Code se abre una figura con Ctrl+P y su ruta PNG completa.

La primera ejecución aceptada está en `resultados/run_20261205T034042977Z/`.
Se verificaron cuatro y ocho pasos por año; se aceptó la segunda malla, con
200 intervalos, 25 controles y costo reintegrado 10.698306372910526.
La única capacidad activa es 2016, con multiplicador 5.713098414099041.
La solución se repitió desde cero sin diferencias en controles ni costo.
Sus figuras están en `Tr4/figuras/J3/E2_inicio_2016/run_20261205T034042977Z/`.
