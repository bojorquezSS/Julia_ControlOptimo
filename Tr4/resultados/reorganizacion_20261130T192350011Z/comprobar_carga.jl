include(joinpath(@__DIR__,"..","..","tr4_control_directo.jl"))
using .Tr4ControlDirecto
println("Carga correcta")
println(seleccionar_experimento(:E1).referencia)
println(seleccionar_experimento(:E2).referencia)
