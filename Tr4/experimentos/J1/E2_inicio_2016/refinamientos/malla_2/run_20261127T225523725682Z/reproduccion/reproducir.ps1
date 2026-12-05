# Reproduce desde el código congelado en otra carpeta; la ejecución de este script depende de la política local.
$ErrorActionPreference = "Stop"
& python -B "$PSScriptRoot\reproducir_malla.py" (Split-Path -Parent $PSScriptRoot) --ejecutar
exit $LASTEXITCODE
