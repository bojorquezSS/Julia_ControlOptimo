<#
Selecciona E1 o E2 y verifica sus controles aceptados sin optimizar por defecto.
Desde Julia_ControlOptimo: .\Tr4\ejecutar_control.ps1 -Experimento E2
Añadir -SoloPruebas ejecuta la regresión completa de ambos experimentos.
Una optimización nueva requiere añadir -Optimizar de forma explícita.
#>
param(
    [ValidateSet('E1','E2')][string]$Experimento = 'E1',
    [switch]$SoloPruebas,
    [switch]$Optimizar,
    [string]$JuliaExe = 'julia'
)
$ErrorActionPreference = 'Stop'
$juliaProject = Split-Path $PSScriptRoot -Parent
if ($SoloPruebas -and $Optimizar) { throw 'SoloPruebas no admite Optimizar' }
if ($SoloPruebas) {
    # Ejecuta las pruebas existentes y la regresión de E1 y E2 sin llamar a Ipopt.
    & $JuliaExe "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'pruebas\regresion_reorganizacion.jl')
} else {
    $argumentos = @("--project=$juliaProject",'--startup-file=no',(Join-Path $PSScriptRoot 'tr4_control_directo.jl'),$Experimento)
    if ($Optimizar) { $argumentos += '--optimizar' }
    # El programa verifica las fuentes archivadas y crea una carpeta de salida nueva.
    & $JuliaExe @argumentos
}
if ($LASTEXITCODE -ne 0) { throw 'Tr4 no superó su validación; revisar el diagnóstico' }

