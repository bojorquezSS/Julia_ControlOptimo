<#
Ejecuta las pruebas existentes y la regresión sin optimizar ni sobrescribir reportes.
Ejemplo desde Julia_ControlOptimo:
  powershell -NoProfile -ExecutionPolicy Bypass -File .\Tr4\pruebas\ejecutar_pruebas.ps1
Utiliza las referencias Python guardadas; no modifica Python_HPV ni regenera datos.
#>
param(
    [string]$JuliaExe = 'julia'
)
$ErrorActionPreference = 'Stop'
$juliaProject = Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
& $JuliaExe "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'regresion_reorganizacion.jl')
if ($LASTEXITCODE -ne 0) { throw 'Falló la validación Julia' }

