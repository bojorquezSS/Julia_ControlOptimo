# Validación del campo vectorial; no importa OptimalControl ni ejecuta optimizadores.
using Test, TOML, SHA, ForwardDiff

include(joinpath(@__DIR__, "..", "f0_f1.jl"))
using .Tr4F0F1

const RTOL_DERIVADAS = 1e-12
const ATOL_DERIVADAS = 1e-14
const ATOL_BALANCE = 1e-13

a_namedtuple(d) = (; (Symbol(k) => v for (k,v) in d)...)

# Reconstruye los proveedores temporales originales de cada referencia Python.
function construir_proveedor(config)
    segments = Tuple(SegmentoTr4(s["years"],
        [s["demographic"][i][j] for i in eachindex(s["years"]), j in 1:3], s["k_f"])
        for s in config["segments"])
    return ProveedorSeleccionadoTr4(a_namedtuple(config["theta"]),
                                    a_namedtuple(config["conditioning"]), segments)
end

# Comprueba ecuaciones, proveedores y diferenciación sin ejecutar optimizadores.
function ejecutar()
    reference = joinpath(@__DIR__, "referencia_python.toml")
    isfile(reference) || error("Ejecute primero generar_referencia_python.py con Python_HPV/.venv")
    data = TOML.parsefile(reference)
    configs = Dict(c["id"] => c for c in data["configurations"])
    providers = Dict(name => construir_proveedor(c) for (name,c) in configs)
    max_error = zeros(8)
    max_F0_error = zeros(8)
    max_rates_error = zeros(16)
    max_balance = zeros(2)
    per_config = Dict(name => zeros(8) for name in keys(configs))
    counts = Dict(name => 0 for name in keys(configs))
    csv_rows = String[]
    source_status = Dict{String,Bool}()
    tests = @testset "Tr4: Python frente a F0 + uF1" begin
        @test data["schema_version"] == 1
        @test Tuple(Symbol.(data["rate_names"])) == NOMBRES_TASAS
        @test data["comparison_rtol"] == RTOL_DERIVADAS
        @test data["comparison_atol"] == ATOL_DERIVADAS
        @test data["balance_atol"] == ATOL_BALANCE
        @test length(data["cases"]) == data["provenance"]["case_count"]
        @test Set(keys(configs)) == Set(["F1", "G"])

        @testset "Referencias de solo lectura" begin
            # Verifica la integridad de todas las fuentes usadas por los oráculos guardados.
            for (path, expected) in zip(data["provenance"]["paths"], data["provenance"]["sha256"])
                unchanged = bytes2hex(sha256(read(path))) == expected
                source_status[path] = unchanged
                @test unchanged
            end
        end

        @testset "Ocho ecuaciones, control y balances" begin
            # Contrasta cada caso de prueba con las ocho derivadas originales de Python.
            for case in data["cases"]
                name = case["configuration"]
                provider = providers[name]
                ay = case["annual_year"]
                rates = ay == -1 ? provider : t -> parametros_seleccionados(t, provider; annual_year=ay)
                p = ParametrosTr4(rates; modo_demografico=Symbol(configs[name]["mode"]))
                t, x, u = case["t"], case["x"], case["u"]
                q = tasas_en(t, p)
                rate_values = [getproperty(q,k) for k in NOMBRES_TASAS]
                f0 = F0(t,x,p)
                f1 = F1(x)
                actual = tr4_rhs_controlado(t,x,p,u)
                @test all(x .>= 0)
                if case["normalized"]
                    @test isapprox(sum(x[1:6]), 1; rtol=0, atol=1e-15)
                    @test isapprox(sum(x[7:8]), 1; rtol=0, atol=1e-15)
                end
                @test all(isapprox.(rate_values, case["rates"]; rtol=RTOL_DERIVADAS, atol=ATOL_DERIVADAS))
                # Las 8 componentes se verifican individualmente contra derivatives de Python.
                for k in 1:8
                    @test isapprox(actual[k],case["expected"][k]; rtol=RTOL_DERIVADAS, atol=ATOL_DERIVADAS)
                    @test isapprox(f0[k],case["expected_F0"][k]; rtol=RTOL_DERIVADAS, atol=ATOL_DERIVADAS)
                end
                @test actual == f0 + u*f1
                @test f1 == [-x[1],x[1],0,0,0,0,0,0]
                @test sum(f1[1:6]) == 0
                @test sum(f1[7:8]) == 0
                # k_f en el proveedor es informativo: no puede entrar dos veces.
                changed = ParametrosTr4(merge(q,(k_f=q.k_f+3,));
                                        modo_demografico=:constant_population_differentiated)
                @test F0(t,x,changed) == f0
                if case["control_name"] == "nulo"
                    @test actual == f0
                elseif case["control_name"] == "historico"
                    @test u == q.k_f
                else
                    @test u == .25
                end
                female, male = sum(actual[1:6]), sum(actual[7:8])
                @test abs(female) <= ATOL_BALANCE
                @test abs(male) <= ATOL_BALANCE
                error = abs.(actual-case["expected"])
                max_error .= max.(max_error,error)
                max_F0_error .= max.(max_F0_error,abs.(f0-case["expected_F0"]))
                max_rates_error .= max.(max_rates_error,abs.(rate_values-case["rates"]))
                max_balance .= max.(max_balance,abs.([female,male]))
                per_config[name] .= max.(per_config[name],error)
                counts[name] += 1
                push!(csv_rows, join((case["id"],name,case["point"],t,ay,case["state_name"],
                    case["control_name"],u,maximum(error),female,male,
                    actual...,case["expected"]...,error...),","))
            end
        end

        @testset "Límites anuales, bloques y cierres de proveedor" begin
            # Revisa los dos proveedores preservados sin interpolar entre bloques distintos.
            for provider in values(providers)
                # Comprueba ambos lados de las fronteras anuales y los saltos históricos.
                for year in 2017:2023
                    t = year-2016
                    left = parametros_seleccionados(t,provider;annual_year=year-1)
                    right = parametros_seleccionados(t,provider;annual_year=year)
                    @test left.k_f != right.k_f
                    @test provider(t) == right
                    @test provider(t-1e-8).k_f == left.k_f
                    @test provider(t+1e-8).k_f == right.k_f
                    if year in (2019,2020,2022)
                        @test left.beta_f != right.beta_f
                        @test left.beta_m != right.beta_m
                        @test left.PL != right.PL
                        @test left.PH != right.PH
                        @test left.PrC != right.PrC
                    else
                        @test left.beta_f == right.beta_f
                        @test left.PL == right.PL
                    end
                end
                @test provider(5.1).J_df == provider(5.9).J_df
                @test provider(7.1).J_df == provider(7.9).J_df
                left2022 = parametros_seleccionados(6.,provider;annual_year=2021)
                right2022 = provider(6.)
                @test left2022.J_df == provider.segmentos[1].demographic[end,1]
                @test right2022.J_df == provider.segmentos[2].demographic[1,1]
                @test left2022.J_df != right2022.J_df
                @test provider(8.) == parametros_seleccionados(8.,provider;annual_year=2023)
                @test_throws DomainError provider(-.1)
                @test_throws DomainError provider(8.1)
                @test_throws ArgumentError parametros_seleccionados(6.,provider;annual_year=2018)
            end
        end

        @testset "Tipos y diferenciación automática" begin
            # Comprueba derivadas respecto de estados, parámetros y tiempo dentro de cada tramo.
            for provider in values(providers)
                p = ParametrosTr4(provider; modo_demografico=:constant_population_differentiated)
                x = [.60,.25,.08,.04,.02,.01,.80,.20]
                u, t = .25, .5
                jac = ForwardDiff.jacobian(z -> tr4_rhs_controlado(t,z,p,u),x)
                @test size(jac) == (8,8)
                @test all(isfinite,jac)
                @test maximum(abs.(sum(jac[1:6,:];dims=1))) <= ATOL_BALANCE
                @test maximum(abs.(sum(jac[7:8,:];dims=1))) <= ATOL_BALANCE
                du = ForwardDiff.jacobian(v -> tr4_rhs_controlado(t,x,p,v[1]),[u])[:,1]
                @test du == F1(x)
                q = provider(t)
                beta_jac = ForwardDiff.jacobian([q.beta_f]) do v
                    pp = ParametrosTr4(merge(q,(beta_f=v[1],));
                                       modo_demografico=:constant_population_differentiated)
                    tr4_rhs_controlado(t,x,pp,u)
                end
                fraction = x[8]/(x[7]+x[8])
                beta_expected = [-fraction*x[1],-fraction*(1-q.eV)*x[2],
                    fraction*(x[1]+(1-q.eV)*x[2]),0,0,0,0,0]
                @test all(isapprox.(beta_jac[:,1],beta_expected;rtol=RTOL_DERIVADAS,atol=ATOL_DERIVADAS))
                s = provider.segmentos[1]
                df_dot = s.demographic[2,1]-s.demographic[1,1]
                d_dot = s.demographic[2,3]-s.demographic[1,3]
                expected_dt_Sf = df_dot*(sum(x[1:6])-x[6]-x[1])+d_dot*x[6]
                dt_Sf = ForwardDiff.derivative(tau -> F0(tau,x,p)[1],t)
                @test isapprox(dt_Sf,expected_dt_Sf;rtol=RTOL_DERIVADAS,atol=ATOL_DERIVADAS)
                @test eltype(tr4_rhs_controlado(big(t),BigFloat.(x),p,big(u))) == BigFloat
                @test eltype(F1(BigFloat.(x))) == BigFloat
            end
            @test_throws DimensionMismatch F1(zeros(7))
            @test_throws ArgumentError F1(fill(NaN,8))
            @test_throws ArgumentError ParametrosTr4((;);modo_demografico=:desconocido)
        end
    end

    header = ["id","configuracion","punto","t","annual_year","estado","control","u",
              "error_maximo","balance_femenino","balance_masculino"]
    append!(header,["julia_"*String(k) for k in COMPARTIMENTOS])
    append!(header,["python_"*String(k) for k in COMPARTIMENTOS])
    append!(header,["error_"*String(k) for k in COMPARTIMENTOS])
    # Separa las salidas nuevas de los reportes históricos de esta carpeta.
    destination = haskey(ENV,"TR4_REPORTES_PRUEBAS") ? ENV["TR4_REPORTES_PRUEBAS"] :
        mktempdir(joinpath(@__DIR__,"..","resultados");prefix="validacion_campo_")
    mkpath(destination)
    open(joinpath(destination,"comparaciones_python_julia.csv"),"w") do io
        println(io,join(header,","))
        foreach(row -> println(io,row),csv_rows)
    end
    summary = Dict(
        "passed" => true,
        "julia_version" => string(VERSION),
        "python_version" => data["python_version"],
        "numpy_version" => data["numpy_version"],
        "cases" => length(data["cases"]),
        "comparison_rtol" => RTOL_DERIVADAS,
        "comparison_atol" => ATOL_DERIVADAS,
        "balance_atol" => ATOL_BALANCE,
        "compartments" => collect(String.(COMPARTIMENTOS)),
        "max_abs_error_by_compartment" => max_error,
        "max_abs_error_F0_by_compartment" => max_F0_error,
        "max_abs_parameter_error" => maximum(max_rates_error),
        "max_abs_female_balance" => max_balance[1],
        "max_abs_male_balance" => max_balance[2],
        "reference_sources_unchanged" => all(values(source_status)),
        "fixtures_sha256" => bytes2hex(sha256(read(reference))),
        "module_sha256" => bytes2hex(sha256(read(joinpath(@__DIR__,"..","f0_f1.jl")))),
        "configurations" => Dict(name=>Dict("cases"=>counts[name],
            "max_abs_error_by_compartment"=>per_config[name],
            "vaccination_formulation"=>configs[name]["vaccination_formulation"],
            "demography_mode"=>configs[name]["mode"]) for name in keys(configs)),
    )
    open(joinpath(destination,"resumen_validacion.toml"),"w") do io
        TOML.print(io,summary;sorted=true)
    end
    println("Comparaciones Python-Julia: ",length(data["cases"]))
    println("Error máximo por componente: ",max_error)
    println("Balances máximos (f,m): ",max_balance)
    println("Error máximo de parámetros: ",maximum(max_rates_error))
    println("Referencias protegidas sin cambios: ",all(values(source_status)))
    println("Reportes nuevos: ",destination)
    return summary
end

ejecutar()

