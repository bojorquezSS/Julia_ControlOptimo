<#
Ejecuta la primera versión exploratoria de Tr4 en forma de Mayer.
Desde Julia_ControlOptimo:
powershell -NoProfile -ExecutionPolicy Bypass -File .\Tr4\ejecutar_control.ps1
Añadir -SoloPruebas para verificar la formulación sin ejecutar Ipopt.
#>
param([switch]$SoloPruebas)
$ErrorActionPreference = 'Stop'
$juliaProject = Split-Path $PSScriptRoot -Parent
$pythonProject = Join-Path (Split-Path $juliaProject -Parent) 'Python_HPV'
$pythonExe = Join-Path $pythonProject '.venv\Scripts\python.exe'
# Recupera los datos originales con caché Python deshabilitada para proteger el proyecto fuente.
& $pythonExe -B (Join-Path $PSScriptRoot 'pruebas\preparar_datos_control.py')
if ($LASTEXITCODE -ne 0) { throw 'Falló la recuperación trazable de F1' }
# Verifica primero dinámica, conversiones y Mayer sin invocar el optimizador.
& julia "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'pruebas\pruebas_control.jl')
if ($LASTEXITCODE -ne 0) { throw 'Fallaron las pruebas matemáticas de Tr4' }
if (-not $SoloPruebas) {
    # Resuelve la configuración explícita del adjunto y exige validación independiente antes de aceptarla.
    & julia "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'tr4_control_directo.jl')
    if ($LASTEXITCODE -ne 0) { throw 'La ejecución no produjo una solución aceptada; revisar su diagnóstico' }
}

