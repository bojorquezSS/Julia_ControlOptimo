<#
Ejecuta exclusivamente la validación de derivadas Python-Julia.
Ejemplo desde Julia_ControlOptimo:
  powershell -NoProfile -ExecutionPolicy Bypass -File .\Tr4\pruebas\ejecutar_pruebas.ps1
También acepta -PythonExe para seleccionar un intérprete con numpy y scipy.
#>
param(
    [string]$PythonRoot = (Join-Path (Split-Path (Split-Path $PSScriptRoot -Parent) -Parent) '..\Python_HPV'),
    [string]$PythonExe = '',
    [string]$JuliaExe = 'julia'
)
$ErrorActionPreference = 'Stop'
$juliaProject = Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
if ([string]::IsNullOrWhiteSpace($PythonExe)) {
    $PythonExe = Join-Path $PythonRoot '.venv\Scripts\python.exe'
}
& $PythonExe -B (Join-Path $PSScriptRoot 'generar_referencia_python.py') --python-root $PythonRoot
if ($LASTEXITCODE -ne 0) { throw 'Falló la generación de la referencia Python' }
& $JuliaExe "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'runtests.jl')
if ($LASTEXITCODE -ne 0) { throw 'Falló la validación Julia' }

