
"""
    SBS - 22/10/2026 - 29/10/2026

    PAQUETE DEL MODELO EPIDEMIOLÓGICO Tr4

    Agrupa los módulos del modelo Tr4 para estudiar
    la transmisión de HPV y la progresión hacia CC.

    Componentes:
        parameters: parametrización epidemiológica.
        initial_conditions: CIs.
        equations: ecuaciones diferenciales del modelo.

    Consideraciones (modo original; constant_population usa d_eff=df):
        El modelo utiliza ocho compartimentos epidemiológicos.

        Una mujer que desarrolla CC permanece en Cf hasta su fallecimiento,
        incluso si supera los 49 años. Cf no presenta egreso por envejecimiento
        Of: su única salida es la mortalidad. La tasa d utiliza la mortalidad
        femenina de 15 años o más y considera la mortalidad específica por CC
        mediante muC. El ingreso procede de H mediante PrC*H:
        dCf/dt = PrC*H - d*Cf, sin añadir Of, df ni otros egresos.

        Se conserva Nf = Sf + Vf + If + L + H + Cf como denominador femenino,
        aunque Cf puede incluir mujeres mayores de 49 años. La fuerza de
        infección masculina sigue siendo beta_m*(If+L+H)/Nf_safe.
        Esta particularidad es una decisión de formulación conservada para
        revisión posterior, no un error confirmado.

        La inicialización del paquete no ejecuta simulaciones ni realiza calibraciones.
"""
from hpv.models.demography import effective_demography
import numpy as np                                          # Valida los estados y construye el vector de derivadas.
from .parameters import Tr4Parameters, Tr4ParameterSeries   # Recibe parámetros instantáneos o series adaptadas de la base central.

# Calcula las ocho derivadas de Tr4 con los parámetros instantáneos recibidos.
def derivatives(state, p: Tr4Parameters, *, demography_mode="original") -> np.ndarray:
    """
    demography_mode selecciona la formulacion compartida; original es el predeterminado.

    Orden Sf,Vf,If,L,H,Cf,Sm,Im; cantidades normalizadas por año con las condiciones revisadas.

    Utiliza tasas centrales de egreso sin valor absoluto ni división adicional por población.
    La fuerza de infección masculina incluye If+L+H.
    """
    x = np.asarray(state, dtype=float)
    # Exige ocho estados finitos en el orden propio de Tr4.
    if x.shape != (8,) or not np.all(np.isfinite(x)):
        raise ValueError("A finite eight-compartment state is required.")
    missing = [name for name in ("beta_f", "beta_m", "k_f") if getattr(p, name) is None]
    # Impide evaluar las ecuaciones si beta o la tasa de vacunación siguen pendientes.
    if missing:
        raise ValueError("Pending Tr4 parameters: " + ", ".join(missing))
    # Exige parámetros instantáneos escalares y finitos, no series temporales completas.
    if not all(np.isscalar(v) and np.isfinite(v) for v in vars(p).values()):
        raise ValueError("Instantaneous parameters must be finite scalars.")
    Sf, Vf, If, L, H, Cf, Sm, Im = x        # Femeninos: susceptibles, vacunadas, HPV, lesiones L/H y CC; masculinos: susceptibles y HPV.
    Nf = Sf + Vf + If + L + H + Cf          # Total femenino actual, incluidos lesiones y CC.
    Nm = Sm + Im                            # Total masculino actual, sin vacunados ni recuperados separados.
    Nf_safe = max(Nf, np.finfo(float).eps)  # Conserva el límite inferior MATLAB del denominador, incluso para Nf negativo.
    Nm_safe = max(Nm, np.finfo(float).eps)  # Protege la división masculina sin modificar los estados.
    d = p.J_d                               # Tasa anual de salida de CC, con muC incluida una sola vez.
    df = p.J_df                             # Tasa anual de egreso femenino sin CC.
    dm = p.J_dm                             # Tasa anual de egreso masculino.
    lambdaf = p.beta_f*(Im/Nm_safe)         # Fuerza de infección femenina por HPV, en años^-1 bajo la convención anual.
    lambdam = p.beta_m*((If+L+H)/Nf_safe)   # Fuerza de infección masculina: incluye mujeres con HPV y lesiones, pero no Cf.
    # Resuelve la demografía en cada evaluación, incluidos los subpasos de RK4.
    demographic = effective_demography(p, Nf, Nm, Cf=Cf, demography_mode=demography_mode)
    A_f, A_m, d = demographic.A_f, demographic.A_m, demographic.d
    return np.array([
        A_f + p.gamma_f*If - (lambdaf + p.k_f + df)*Sf,             # Sf: entrada demográfica y recuperación menos infección, vacunación y salida demográfica.
        p.k_f*Sf - (lambdaf*(1-p.eV) + df)*Vf,                        # Vf: vacunación menos infección residual y salida demográfica; eV es adimensional.
        lambdaf*(Sf+(1-p.eV)*Vf) + p.r_I*L - (p.PL+p.gamma_f+df)*If,  # If: infección y regresión desde L menos progresión, recuperación y salida demográfica.
        p.PL*If + p.r_L*H - (p.r_I+p.PH+df)*L,                        # L: progresión desde If y regresión desde H menos retorno a If, progresión a H y salida demográfica.
        p.PH*L - (p.r_L+p.PrC+df)*H,                                  # H: progresión desde L menos regresión a L, progresión a CC y salida demográfica.
        p.PrC*H - d*Cf,                                               # Cf: entrada desde H menos la salida d*Cf con mortalidad específica por CC, sin añadir df*Cf.
        A_m + p.gamma_m*Im - (lambdam+dm)*Sm,                       # Sm: entrada demográfica y recuperación menos infección y salida demográfica.
        lambdam*Sm - (p.gamma_m+dm)*Im,                               # Im: infección por HPV menos recuperación y salida demográfica.
    ])

# Selecciona los parámetros para el tiempo transcurrido y evalúa las ecuaciones sin integrar.
def rhs(t: float, state, parameters: Tr4ParameterSeries, *, demography_mode="original") -> np.ndarray:
    """Evalúa los parámetros temporales originales y después las ecuaciones; no incluye un integrador."""
    return derivatives(state, parameters.at_time(t), demography_mode=demography_mode)

# # END # #
