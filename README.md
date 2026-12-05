# Julia_ControlOptimo

Proyecto de investigación en Julia para modelación y control óptimo.
Incluye el campo vectorial de Tr4 para VPH/HPV y cáncer cervical (CC),
experimentos de vacunación y ejemplos del problema de Goddard mediante
métodos directos e indirectos.

La organización actual combina módulos, ejecutores y referencias de
experimentos. El código Tr4 se relaciona con los datos, formulaciones y
calibraciones de [Python_HPV](https://github.com/bojorquezSS/Python_HPV).

## Requisitos e instalación

- Git para clonar y sincronizar los repositorios.
- Julia 1.13.4 como versión de referencia registrada en `Manifest.toml` y
  utilizada para comprobar el ejemplo mínimo de este README.
- Acceso a las fuentes y resultados Python indicados por cada experimento
  cuando se ejecuten validaciones o controles basados en F1.

Los comandos de terminal siguientes utilizan PowerShell. Para una copia nueva,
ejecutar desde la carpeta que contendrá ambos proyectos:

```powershell
git clone https://github.com/bojorquezSS/Python_HPV.git
git clone https://github.com/bojorquezSS/Julia_ControlOptimo.git
cd Julia_ControlOptimo
julia --version
julia --project=. --startup-file=no -e 'using Pkg; Pkg.instantiate()'
```

Si ya existen las copias locales, entrar en `Julia_ControlOptimo` y ejecutar
solo los dos últimos comandos. `Pkg.instantiate()` prepara las dependencias
registradas; la primera instalación puede descargar paquetes y artefactos
y realizar precompilación.

`Project.toml` declara dependencias como OptimalControl, NLPModelsIpopt,
OrdinaryDiffEq, ForwardDiff y Plots. `Manifest.toml` registra su resolución
concreta. Los ejecutores deben iniciarse con `--project=.` desde esta carpeta
para utilizar ese entorno.

## Primera comprobación: dirección de vacunación de Tr4

Esta comprobación es independiente de los archivos históricos y de los
optimizadores. Solo carga el módulo del campo vectorial y comprueba la
transferencia de susceptibles a vacunadas.

Abrir Julia desde la raíz del repositorio:

```powershell
julia --project=. --startup-file=no
```

En la consola de Julia, ejecutar:

```julia
include("Tr4/f0_f1.jl")
using .Tr4F0F1

x = [0.90, 0.05, 0.03, 0.01, 0.009, 0.001, 0.95, 0.05]
v = F1(x)
@assert v == [-0.9, 0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
@assert sum(v[1:6]) == 0.0
println(v)
```

La salida esperada es:

```text
[-0.9, 0.9, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
```

`F1(x)` es la dirección de vacunación del sistema afín; los valores anteriores
son un estado de ejemplo, no una calibración F1. El orden del estado es
`(Sf, Vf, If, L, H, Cf, Sm, Im)`. El campo completo se calcula mediante
`tr4_rhs_controlado(t, x, p, u) = F0(t, x, p) + u * F1(x)`.

En este módulo, `t` se mide en años desde 2016 y `u` es una tasa instantánea de
vacunación. Los problemas J2 y J3 adaptan sus controles relativos a esa tasa.
La comprobación mínima no resuelve una optimización ni valida una trayectoria
epidemiológica completa.

## Experimentos de control Tr4

| Familia | Configuración | Experimentos |
|---|---|---|
| J1 | [Problema y parámetros](Tr4/configuracion_control/J1/) | [E1](Tr4/experimentos/J1/E1_inicio_2024/) y [E2](Tr4/experimentos/J1/E2_inicio_2016/). |
| J2 | [Problema y parámetros](Tr4/configuracion_control/J2/) | [E1](Tr4/experimentos/J2/E1_inicio_2024/) y [E2](Tr4/experimentos/J2/E2_inicio_2016/). |
| J3 | [Problema y parámetros](Tr4/configuracion_control/J3/) | [E1](Tr4/experimentos/J3/E1_inicio_2024/) y [E2](Tr4/experimentos/J3/E2_inicio_2016/). |

J1 utiliza una tasa de vacunación ligada a una cobertura máxima. J2 utiliza
una desviación relativa respecto de una tasa anual de referencia. J3 conserva
esa parametrización y añade capacidad anual de vacunación.

E1 inicia la intervención en 2024 y E2 en 2016. El estado terminal al inicio
de 2041 permite incluir el año completo 2040. Las condiciones, objetivos,
pesos y criterios de aceptación se encuentran en los archivos de cada familia.

### Fuentes y condiciones previas

Para estos flujos, disponer de Julia y clonar ambos repositorios no basta
necesariamente para reproducir una ejecución histórica:

- Las instantáneas F1 leen archivos de Python y verifican sus huellas SHA-256.
- Algunos manifiestos conservan rutas absolutas del equipo de origen.
- Hay validaciones de preservación que comparan inventarios de archivos de
  etapas anteriores de la investigación.
- Algunas copias de auditoría y salidas temporales están excluidas de Git.

Comprobar las fuentes exigidas por el ejecutor antes de lanzar un experimento.
Un error de ruta o de integridad debe investigarse junto con su manifiesto de
procedencia; no implica que falte instalar un paquete de Julia.

### Puntos de entrada

Una vez disponibles las fuentes históricas correspondientes, J1 permite
verificar sus controles aceptados mediante:

```powershell
julia --project=. --startup-file=no Tr4/tr4_control_directo.jl E1
julia --project=. --startup-file=no Tr4/tr4_control_directo.jl E2
```

El ejecutor de J1 verifica resultados por defecto. Añadir `--optimizar` solicita
una optimización nueva y puede requerir bastante más tiempo.

J3 dispone de validaciones previas separadas de la optimización:

```powershell
julia --project=. --startup-file=no Tr4/experimentos/J3/E1_inicio_2024/ejecutar_validacion.jl
julia --project=. --startup-file=no Tr4/experimentos/J3/E2_inicio_2016/ejecutar_validacion.jl
```

Sus ejecutores `ejecutar_optimizacion.jl` requieren como argumento la carpeta
de una validación previa aceptada. Consultar los lanzadores y criterios del
experimento elegido antes de iniciarlos.

## Pruebas y validación científica

La suite [Tr4/pruebas/](Tr4/pruebas/) incluye comprobaciones del campo vectorial,
comparaciones con Python, derivadas y regresiones de experimentos. Varias
dependen de las fuentes y referencias descritas anteriormente.

Para la regresión de reorganización de J1, con esas fuentes disponibles:

```powershell
julia --project=. --startup-file=no Tr4/pruebas/regresion_reorganizacion.jl
```

Este ejecutor escribe un informe nuevo en `Tr4/resultados/`. Es una validación
con referencias históricas, distinta de la comprobación mínima autocontenida
mostrada al principio. La aceptación de un control exige revisar los criterios
numéricos y científicos de su experimento.

## Organización

| Ruta | Contenido |
|---|---|
| `Project.toml`, `Manifest.toml` | Dependencias y entorno registrado de Julia. |
| `ejemplos/` | Problema de Goddard con métodos directo e indirecto. |
| `figuras/` | Figuras de los ejemplos generales. |
| `Tr4/f0_f1.jl` | Campo vectorial y dirección de vacunación Tr4. |
| `Tr4/src/` | Proveedores de datos y utilidades de salida compartidas. |
| `Tr4/configuracion_control/` | Configuraciones y problemas J1, J2 y J3. |
| `Tr4/experimentos/` | Ejecutores, referencias y resultados de cada experimento. |
| `Tr4/pruebas/` | Pruebas y validaciones. |
| `Tr4/resultados/`, `Tr4/figuras/` | Resultados y figuras compartidos de Tr4. |
| `Tr4/elegibilidad/` | Desarrollo del mecanismo de cohortes elegibles. |
| `Tr4/organizacion/` | Herramientas y evidencias de reorganización. |

## Conservación y sincronización de resultados

Conservar la configuración, el entorno y los commits de Julia y Python
utilizados en cada ejecución. Los resultados anteriores y sus manifiestos
permiten rastrear la procedencia de los experimentos; los nuevos ejecutores
deben utilizar destinos de salida nuevos cuando así lo exige su contrato.

La [guía de sincronización](SINCRONIZACION.txt) describe los comandos de Git
para guardar versiones locales, subir cambios y traer actualizaciones.
