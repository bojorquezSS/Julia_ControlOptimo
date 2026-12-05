# Conserva tolerancias, inicialización, colocación e Ipopt originales de J2-E1.
const UMBRAL_REFERENCIA = 6.118284656
const TOL_COSTO = 1e-7
const TOL_ESTADO = 1e-7

# Construye la semilla factible u=0 con la integración validada y la malla anual de J1-E1.
function preparar_nlp(data)
    cfg = FIJOS.Tr4Configuracion.ConfiguracionControl()
    seed = FIJOS.simular(zeros(17), data)
    # CTModels puede sondear t=0 al leer la semilla; solo se acota ese sondeo.
    initial_state = t -> begin
        tau = clamp(t, 8.0, 25.0)
        i = FIJOS.Tr4Configuracion.indice_anual(tau, cfg)
        y = seed.segmentos[i](tau)
        vcat(y[1:8], y[16])
    end
    initial_control = t -> 0.0
    ocp = construir_problema(data, cfg)
    docp = CD.direct_transcription(ocp, :adnlp, :ipopt; time_grid=collect(8.0:25.0),
        disc_method=:gauss_legendre_3, adnlp_backend=:manual,
        init=(state=initial_state, control=initial_control))
    positions = [only(CD.get_OCP_control_at_time_step(collect(1:docp.dim_NLP_variables), docp, i)) for i in 1:17]
    all(docp.nlp.meta.lvar[positions] .== -1) && all(docp.nlp.meta.uvar[positions] .== 1) ||
        error("La transcripción no conservó ambas cotas del control")
    all(iszero, docp.nlp.meta.x0[positions]) || error("La semilla debe ser u_f=0")
    return (docp=docp, seed=seed, cfg=cfg)
end

# Resuelve desde la misma semilla y conserva el estado nativo de Ipopt y su archivo de registro.
function resolver(docp, seed, log_path; print_level=5)
    copyto!(docp.nlp.meta.x0, seed)
    # Ipopt solo admite ASCII en opciones de texto; el nombre relativo evita el acento de la ruta.
    stats = cd(dirname(log_path)) do
        NLPModelsIpopt.ipopt(docp.nlp; tol=1e-10, max_iter=1000,
            print_level=print_level, bound_relax_factor=0.0,
            output_file=basename(log_path), file_print_level=5)
    end
    return extraer_solucion(docp, stats)
end
