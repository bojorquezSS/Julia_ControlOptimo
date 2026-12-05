# J2-E2: 2016–2040

Este experimento conserva los ocho estados originales, F1 seleccionado, el cierre
`constant_population_differentiated`, B2=6 y 25 controles anuales en [-1,1].
El estado inicial es `state_2016`; el estado de 2024 es endógeno y el terminal es libre.

La referencia nominal usa las ocho coberturas del CSV `vacunacion_anual.csv` de F1
y 1 desde 2024. La conversión es `-log1p(-c*w)`, con un solo peso poblacional.
El 99.21 % de 2017 se conserva. La tasa aplicada es `(1+u)*k_ref` y el flujo
es `k_f*Sf`. La cobertura nominal equivalente es un indicador, sin recorte.

## Reutilización y preservación

`j2_e2.jl` carga el módulo validado de E1 y reutiliza directamente su dinámica,
flujos, pesos y contadores. Un adaptador tipado amplía la referencia histórica
sin modificar los métodos originales para los datos de E1.
`validacion_e2.jl` reutiliza las cuadraturas y los criterios originales; solo
adapta las comprobaciones de condición inicial y número de controles.
El integrador independiente usa Tsit5, el proveedor archivado de J1 y Simpson
con 400/800 subdivisiones por año; el camino principal utiliza Vern9.

`reutilizacion.jl` importa definiciones concretas mediante el árbol sintáctico,
sin transformar sus cuerpos ni ejecutar los lanzadores de otros experimentos.
Así se reutilizan `resolver` de la discretización canónica de J2 y la reducción
anual exacta de J1-E2. También se contrasta el campo Mayer con el original de J2.
Las fuentes y sus huellas quedan registradas en `fuentes.toml`.
Ningún archivo existente de J1, J2-E1, F1 o del modelo necesita editarse.

## Ejecución desde la raíz Julia_ControlOptimo

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J2/E2_inicio_2016/ejecutar_fijos.jl
julia --project=. --startup-file=no Tr4/experimentos/J2/E2_inicio_2016/ejecutar_optimizacion.jl Tr4/experimentos/J2/E2_inicio_2016/controles_fijos/run_20261205T020050877Z
```

El segundo comando exige un informe previo aceptado. Para usar una nueva ejecución
de controles fijos, sustituir su última ruta por la carpeta recién generada.
Cada ejecución crea una carpeta nueva y no sobrescribe resultados anteriores.

La optimización parte de cero y mantiene GL3, backend `manual`, tolerancia Ipopt
1e-10, máximo 1000 iteraciones y `bound_relax_factor=0`.
La malla anual y los refinamientos de 2 y 4 pasos por año se conservan separados;
la identificación exacta deja siempre 25 controles independientes.
Solo se permite llegar a 8 pasos si las mallas anteriores no satisfacen los criterios.

La aceptación exige error de estado y de contador de costo <=1e-7 en todos los
nodos, diferencia Mayer–cuadratura <=1e-7 y costo no mayor que la referencia
propia de E2. La convergencia entre mallas exige cambio de controles <=1e-6 y
de costo reintegrado <=1e-7, junto con los balances y validaciones independientes.
La malla aceptada se repite desde cero y se verifica el gradiente proyectado del
costo reintegrado. No se afirma optimalidad global.

## Salidas de esta ejecución

- Controles fijos: `controles_fijos/run_20261205T020050877Z/`.
- Optimización y diagnóstico: `optimizacion/resultados/run_20261205T020547931Z/`.
- Figuras PNG/PDF con etiquetas en inglés:
  `Tr4/figuras/J2/E2_inicio_2016/run_20261205T020547931Z/`.
- `preservacion_inicial.toml` protege los 819 archivos previos de Tr4; el proveedor
  F1 comprueba además sus fuentes externas originales.

Los eventos y vacunaciones se guardan normalizados. Multiplicar por 100000 permite
expresarlos por población de referencia de cada sexo; los contadores de vacunación
registran eventos nuevos desde 2016, no cobertura ni personas únicas.
Para abrir una figura en VS Code, usar Ctrl+P y pegar su ruta PNG completa.
