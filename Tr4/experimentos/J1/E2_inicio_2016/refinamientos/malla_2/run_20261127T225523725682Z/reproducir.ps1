param([switch]$Ejecutar)
# Usa el entorno bloqueado y las copias locales de este experimento, sin actualizar paquetes.
$ErrorActionPreference = "Stop"
$experimentRoot = $PSScriptRoot
$mode = if ($Ejecutar) { "--ejecutar" } else { "--solo-validar" }
& julia "--project=$experimentRoot\codigo" --startup-file=no "$experimentRoot\codigo\lanzador_experimento.jl" $experimentRoot $mode
exit $LASTEXITCODE
