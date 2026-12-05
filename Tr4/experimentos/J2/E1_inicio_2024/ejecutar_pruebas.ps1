<#
Ejecuta tres políticas fijas de J2-E1 y sus pruebas; no admite optimización.
Desde Julia_ControlOptimo:
  .\Tr4\experimentos\J2\E1_inicio_2024\ejecutar_pruebas.ps1
Cada ejecución crea una carpeta nueva dentro de J2-E1\resultados.
#>
param([string]$JuliaExe = 'julia')
$ErrorActionPreference = 'Stop'
$juliaProject = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '..\..\..\..'))
# Usa el entorno existente sin instalar paquetes ni alterar sus manifiestos.
& $JuliaExe "--project=$juliaProject" --startup-file=no (Join-Path $PSScriptRoot 'ejecutar_validacion.jl')
if ($LASTEXITCODE -ne 0) { throw 'J2-E1 no superó sus pruebas; revisar validacion.toml y la salida Julia' }
