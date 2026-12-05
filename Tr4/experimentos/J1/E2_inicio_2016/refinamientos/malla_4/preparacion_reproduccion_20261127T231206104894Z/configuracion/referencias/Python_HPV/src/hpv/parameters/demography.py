"""
    SBS - 21/10/2026-27/10/2026

    Datos migrados de: 9 - Parametrización Revisada/main_BD_ParamRev2016_2040.m
    Fecha de ediciòn del Script original en MATLAB: 10/09/2026

    Contiene los datos demográficos y calcula ingresos, egresos, mortalidades 
    y vacunación inicial según la parametrización revisada de MATLAB.


    Referencias Datos: 
      - Proyecciones poblacionales             → Conapo       - R443 & R444 
      - Defunciones CC del                     → INEGI en EDR - R483
      - Muertes durante el año y supervivencia → GLOBOCAN     - R520


    NOTA: Los comentarios completos y referencias se preservan en el snapshot de fuente
    de tests/fixtures/demography. No se infiere bibliografia ausente.

"""
from dataclasses import dataclass            # Permite definir contenedores separados para entradas y resultados demográficos.
import numpy as np                           # Proporciona arreglos y operaciones numéricas sobre las series anuales.
from numpy.typing import NDArray             # Permite anotar los tipos esperados de los arreglos, sin validarlos automáticamente.
from hpv.utils.numerics import matlab_round  # Reutiliza la regla de redondeo compatible con el procedimiento MATLAB.

MATLAB_SOURCE = "9 - Parametrización Revisada/main_BD_ParamRev2016_2040.m" # Identifica el script de origen; esta cadena no carga el archivo.
SCALE_100K = 1e5                                                           # Escala presentación: 100,000 habitantes.
SCALE_SIM = 1                                                              # Escala simulación: Normalizada a 1. 

# Anchura compartida por los cálculos demográficos y la construcción de CI.
COHORT_WIDTH = 5

# Datos y proyecciones de la Conapo - R443 & R444  y Defunciones CC del INEGI EDR - R483
_INPUT_COUNTS = {
    # === Población masculina de 15 a 19 años === Conapo - R443 & R444
    "P15_19_m": (
        5856871,  # 2016
        5847759,  # 2017
        5841073,  # 2018
        5830645,  # 2019
        5800500,  # 2020
        5763717,  # 2021
        5763955,  # 2022
        5768790,  # 2023
        5793558,  # 2024
        5800343,  # 2025
        5813325,  # 2026
        5776564,  # 2027
        5755849,  # 2028
        5692954,  # 2029
        5629599,  # 2030
        5572848,  # 2031
        5505660,  # 2032
        5428826,  # 2033
        5387709,  # 2034
        5336976,  # 2035
        5304703,  # 2036
        5271861,  # 2037
        5216848,  # 2038
        5185157,  # 2039
        5137797,  # 2040
    ),

    # === Población masculina total de 15 a 49 años === Conapo - R443 & R444
    "Nm_datos": (
        32395433,  # 2016
        32661942,  # 2017
        32963013,  # 2018
        33292562,  # 2019
        33521831,  # 2020
        33697514,  # 2021
        33988771,  # 2022
        34246138,  # 2023
        34560865,  # 2024
        34807155,  # 2025
        35096359,  # 2026
        35266309,  # 2027
        35564806,  # 2028
        35735993,  # 2029
        35894127,  # 2030
        36071541,  # 2031
        36178277,  # 2032
        36206491,  # 2033
        36338590,  # 2034
        36364730,  # 2035
        36427378,  # 2036
        36384058,  # 2037
        36269244,  # 2038
        36230398,  # 2039
        36160048,  # 2040
    ),

    # === Población femenina de 15 a 19 años. === Conapo - R443 & R444
    "P15_19_f": (
        5666681,  # 2016
        5670370,  # 2017
        5665627,  # 2018
        5647119,  # 2019
        5618427,  # 2020
        5589928,  # 2021
        5571193,  # 2022
        5564568,  # 2023
        5564987,  # 2024
        5563771,  # 2025
        5552393,  # 2026
        5525315,  # 2027
        5483373,  # 2028
        5431776,  # 2029
        5374631,  # 2030
        5312014,  # 2031
        5246424,  # 2032
        5186298,  # 2033
        5133152,  # 2034
        5085738,  # 2035
        5049834,  # 2036
        5021076,  # 2037
        4987097,  # 2038
        4945825,  # 2039
        4898899,  # 2040
    ),

    # === Población femenina total de 15 a 49 años. === Conapo - R443 & R444
    "Nf_datos": (
        33866746,  # 2016
        34153811,  # 2017
        34429935,  # 2018
        34689270,  # 2019
        34920702,  # 2020
        35124131,  # 2021
        35326534,  # 2022
        35530472,  # 2023
        35720978,  # 2024
        35896579,  # 2025
        36056351,  # 2026
        36199898,  # 2027
        36327781,  # 2028
        36440649,  # 2029
        36535010,  # 2030
        36602958,  # 2031
        36641190,  # 2032
        36658003,  # 2033
        36657719,  # 2034
        36639103,  # 2035
        36604349,  # 2036
        36548740,  # 2037
        36468812,  # 2038
        36365690,  # 2039
        36236511,  # 2040
    ),

    # === Población masculina de 45 a 49 años === Conapo - R443 & R444
    "P45_49_m": (
        3455758,  # 2016
        3520792,  # 2017
        3578399,  # 2018
        3631232,  # 2019
        3654698,  # 2020
        3660792,  # 2021
        3660927,  # 2022
        3652673,  # 2023
        3650102,  # 2024
        3649406,  # 2025
        3663616,  # 2026
        3699570,  # 2027
        3772873,  # 2028
        3865470,  # 2029
        3971533,  # 2030
        4094965,  # 2031
        4215714,  # 2032
        4327959,  # 2033
        4444074,  # 2034
        4545625,  # 2035
        4653829,  # 2036
        4746558,  # 2037
        4825778,  # 2038
        4894107,  # 2039
        4943240,  # 2040
    ),

    # === Población femenina de 45 a 49 años === Conapo - R443 & R444
    "P45_49_f": (
        3757511,  # 2016
        3854661,  # 2017
        3951283,  # 2018
        4042905,  # 2019
        4120099,  # 2020
        4176773,  # 2021
        4219707,  # 2022
        4252152,  # 2023
        4275120,  # 2024
        4296374,  # 2025
        4324084,  # 2026
        4364120,  # 2027
        4417170,  # 2028
        4480686,  # 2029
        4550676,  # 2030
        4622365,  # 2031
        4692434,  # 2032
        4759970,  # 2033
        4825998,  # 2034
        4893901,  # 2035
        4966238,  # 2036
        5038932,  # 2037
        5104592,  # 2038
        5156962,  # 2039
        5190193,  # 2040
    ),

    # === Defunciones masculinas de 15 a 49 años. === Conapo - R443 & R444
    "Def_m_15_49": (
        111070,  # 2016
        126058,  # 2017
        130489,  # 2018
        132996,  # 2019
        188111,  # 2020
        197503,  # 2021
        135101,  # 2022
        136205,  # 2023
        137064,  # 2024
        137922,  # 2025
        138615,  # 2026
        139259,  # 2027
        139728,  # 2028
        140083,  # 2029
        140250,  # 2030
        140239,  # 2031
        140018,  # 2032
        139613,  # 2033
        139014,  # 2034
        138267,  # 2035
        137404,  # 2036
        136425,  # 2037
        135342,  # 2038
        134145,  # 2039
        132807,  # 2040
    ),

    # === Defunciones femeninas de 15 a 49 años. === Conapo - R443 & R444
    "Def_f_15_49": (
        43570,  # 2016
        45145,  # 2017
        46414,  # 2018
        47538,  # 2019
        67475,  # 2020
        72727,  # 2021
        45212,  # 2022
        44702,  # 2023
        44013,  # 2024
        43416,  # 2025
        42749,  # 2026
        42160,  # 2027
        41538,  # 2028
        40961,  # 2029
        40356,  # 2030
        39762,  # 2031
        39139,  # 2032
        38512,  # 2033
        37861,  # 2034
        37205,  # 2035
        36542,  # 2036
        35861,  # 2037
        35165,  # 2038
        34449,  # 2039
        33711,  # 2040
    ),

    # === Población femenina de 15 años o más. === Conapo - R443 & R444
    "Nf_15mas": (
        46370379,  # 2016
        47094119,  # 2017
        47825286,  # 2018
        48553789,  # 2019
        49200056,  # 2020
        49759495,  # 2021
        50399857,  # 2022
        51126951,  # 2023
        51846191,  # 2024
        52551277,  # 2025
        53235734,  # 2026
        53896016,  # 2027
        54533667,  # 2028
        55152279,  # 2029
        55751349,  # 2030
        56325579,  # 2031
        56874087,  # 2032
        57406534,  # 2033
        57927302,  # 2034
        58433929,  # 2035
        58926244,  # 2036
        59398595,  # 2037
        59847955,  # 2038
        60276631,  # 2039
        60683980,  # 2040
    ),

    # === Defunciones femeninas de 15 años o más. === Conapo - R443 & R444
    "Def_f_15mas": (
        293210,  # 2016
        298101,  # 2017
        305019,  # 2018
        316033,  # 2019
        478267,  # 2020
        500999,  # 2021
        326843,  # 2022
        334676,  # 2023
        341858,  # 2024
        349656,  # 2025
        357192,  # 2026
        365195,  # 2027
        373146,  # 2028
        381483,  # 2029
        389887,  # 2030
        398619,  # 2031
        407493,  # 2032
        416668,  # 2033
        426014,  # 2034
        435636,  # 2035
        445468,  # 2036
        455525,  # 2037
        465789,  # 2038
        476275,  # 2039
        486950,  # 2040
    ),

    # === Defunciones por CC en mujeres de 15-49 años === INEGI→EDR - R483
    "Def_CC_15_49": (
        1278,  # 2017
        1279,  # 2018
        1299,  # 2019
        1349,  # 2020
        1420,  # 2021
        1425,  # 2022
        1526,  # 2023
    ),

    # === Defunciones por CC en mujeres de 15 años o más. === INEGI→EDR - R483
    "Def_CC_15mas": ( 
        4061,  # 2017
        4137,  # 2018
        4022,  # 2019
        4211,  # 2020
        4275,  # 2021
        4241,  # 2022
        4500,  # 2023
    ),
}

# Organizar los datos demográficos necesarios para los cálculos.
# Conteos originales separados de las estimaciones.
@dataclass
class DemographyInputs:
    years: NDArray[np.int64]          # Eje de las series demográficas completas (2016-2040).
    cc_years: NDArray[np.int64]       # Eje de las series de defunciones por CC (2017-2023).
    pob: dict[str, NDArray[np.int64]] # Series por nombre; sus unidades y periodos dependen de cada variable. → pob: personas o defunciones.
    muertes_CC_GLOBOCAN: int = 4967   # Muertes durante el año. - GLOBOCAN R520
    prevalencia5_CC: int = 40434      # Mujeres vivas diagnosticadas en 5 años. - GLOBOCAN R520

# Almacena los resultados del cálculo demográfico, separados de los conteos originales.
# No calcula parámetros ni copia automáticamente sus contenidos.
@dataclass
class DemographyParameters:
    """
        Parametros de simulacion sin redondeo, con nombres MATLAB.
    
        A_z: fraccion/ano. A_z_100mil: personas/ano por 100 000.
        O_z, mortalidades, df, dm, d: ano^-1.
        N0 y CI_V: poblacion normalizada, adimensional.
        Nota de ubicación actual: CI_V se almacena en InitialConditions;
        A_z_100mil se obtiene únicamente mediante presentation_values.

    """
    years: NDArray[np.int64]                    # Eje de las series anuales (2016–2040).
    pf: dict[str, float | NDArray[np.float64]]  # Valores escalares y series, con unidades según cada parámetro.
    pm: dict[str, float | NDArray[np.float64]]  # Valores escalares y series, separados de los conteos de entrada.


# Construye las entradas originales en objetos nuevos, sin ejecutar MATLAB.
# Devuelve copias independientes; no requiere MATLAB en ejecucion.
def original_inputs() -> DemographyInputs:
    # Crea el contenedor; los datos GLOBOCAN no indicados usan los valores de la clase.
    return DemographyInputs(
        years=np.arange(2016, 2041, dtype=np.int64),    # Eje completo: np.arange excluye 2041 y conserva años enteros.
        cc_years=np.arange(2017, 2024, dtype=np.int64), # Eje de las series originales de defunciones por CC.

        # Convierte cada tupla en un arreglo independiente, conservando nombre y orden.
        pob={name: np.array(values, dtype=np.int64)
             for name, values in _INPUT_COUNTS.items()},
    )

#  Reproduce operaciones MATLAB en el orden original, sin ajustes.
def calculate_demography(data: DemographyInputs | None = None, *, cohort_width: float = COHORT_WIDTH) -> DemographyParameters:
    # Si no se proporcionan entradas, recupera las originales.
    if data is None:
        data = original_inputs()

    # Exige los periodos implementados; no permite ampliar años solo cambiando las tablas.
    if not np.array_equal(data.years, np.arange(2016, 2041)):
        raise ValueError("El eje poblacional debe ser 2016-2040.")
    if not np.array_equal(data.cc_years, np.arange(2017, 2024)):
        raise ValueError("El eje CC debe ser 2017-2023.")

    # Comprueba la longitud de cada serie requerida.
    for name in _INPUT_COUNTS:
        expected = 7 if name.startswith("Def_CC_") else 25
        if np.asarray(data.pob[name]).shape != (expected,):
            raise ValueError(f"{name} debe tener {expected} elementos en una dimension.")

    # Poblaciones iniciales N0_z.
    pob = data.pob
    pf = {"N0F_100mil": SCALE_100K, "N0F": SCALE_100K / SCALE_100K}
    pm = {"N0M_100mil": SCALE_100K, "N0M": SCALE_100K / SCALE_100K}

    # Ingreso al cumplir 15 años.
    # A_z - Flujo de entrada en S para población z.
    # → ¿Normalizar? - Si. 
    # → Simulación - fraccion de poblacion/año → Normalizado:
    pm["Am"] = (pob["P15_19_m"] / cohort_width) / pob["Nm_datos"]
    pf["Af"] = (pob["P15_19_f"] / cohort_width) / pob["Nf_datos"]
    # → Presentación: Ver ultima función: presentation_values

    # Egreso al cumplir 50 años 
    # O_z - Tasa anual de egreso z por cumplir 50 años [ano^-1]. 
    # → ¿Normalizar? - No.
    # → Simulación = Presentación:
    pm["Om"] = (pob["P45_49_m"] / cohort_width) / pob["Nm_datos"]
    pf["Of"] = (pob["P45_49_f"] / cohort_width) / pob["Nf_datos"]
    # → Presentación: Ver ultima función: presentation_values

    # Mortalidad general 
    # m_z - de 15 a 49 años; m_f* - de 15 años o más
    # → ¿Normalizar? - No.
    # → Simulación:
    pm["mm"]   = pob["Def_m_15_49"] / pob["Nm_datos"]
    pf["mf"]   = pob["Def_f_15_49"] / pob["Nf_datos"]
    pf["mfAs"] = pob["Def_f_15mas"] / pob["Nf_15mas"]
    # → Presentación: Ver ultima función: presentation_values

    # MATLAB 2:8 -> Python 1:8, periodo exacto 2017-2023.
    # Mortalidad promedio asociada a CC:
    #   mC - mujeres de 15-49 años; mC* - mujeres de 15 años o más.
    # Mortalidad especifica entre mujeres con CC - GLOBOCAN (2024) - R520:
    #   \mu_C - Aproximación de la tasa anual de mortalidad entre mujeres diagnosticadas con CC.
    # → ¿Normalizar? - No.
    # → Simulación:
    pf["mC"] = np.sum(pob["Def_CC_15_49"]) / np.sum(pob["Nf_datos"][1:8])
    pf["mCAs"] = np.sum(pob["Def_CC_15mas"]) / np.sum(pob["Nf_15mas"][1:8]) 
    pf["muC"] = data.muertes_CC_GLOBOCAN / data.prevalencia5_CC              # Tasa para todo el periodo (invarianten en el t).
    # → Presentación: Ver ultima función: presentation_values

    # Egreso (d_z y d)
    # → ¿Normalizar? - No.
    # → Simulación:
    # Tasas totales de egreso...
    pm["dm"] = pm["Om"] + pm["mm"]                   # masculino de 15-49 años [año^-1]
    pf["df"] = pf["Of"] + pf["mf"] - pf["mC"]        # femenido de 15-49 años sin CC [año^-1]
    pf["d"] = (pf["mfAs"] - pf["mCAs"]) + pf["muC"]  # del compartimento C [año^-1]
    # → Presentación: Ver ultima función: presentation_values



    return DemographyParameters(data.years.copy(), pf, pm)

# BD para A2 K&K con datos de 2022
def extract_a2_2022(result: DemographyParameters) -> dict[str, dict[str, float]]:
    # Localiza la primera posición correspondiente a 2022.
    index = int(np.flatnonzero(result.years == 2022)[0])
    pf, pm = result.pf, result.pm

    # Reúne la escala femenina y los valores constantes.
    female = {"N0f": float(pf["N0F"])}
    female.update({key: float(pf[key]) for key in ("mC", "mCAs", "muC")})

    # Añade los valores anuales y conserva el nombre dC utilizado en A2.
    female.update({key: float(pf[key][index]) for key in ("Af", "Of", "mf", "mfAs", "df")})
    female["dC"] = float(pf["d"][index])

    # Reúne la escala masculina y los valores anuales.
    male = {"N0m": float(pm["N0M"])}
    male.update({key: float(pm[key][index]) for key in ("Am", "Om", "mm", "dm")})

    return {"A2_2022_pf": female, "A2_2022_pm": male}

# Valores reescalados para facilitar su visualización.
def presentation_values(result: DemographyParameters) -> dict[str, float | NDArray[np.float64]]:
    pf, pm = result.pf, result.pm

    return {
        # Ingresos anuales por cada 100 000 habitantes.
        "Am_100mil": matlab_round(pm["Am"] * SCALE_100K, 2),
        "Af_100mil": matlab_round(pf["Af"] * SCALE_100K, 2),

        # Egresos anuales por cada 100 000 habitantes.
        "Om_100mil": matlab_round(pm["Om"] * SCALE_100K, 2),
        "Of_100mil": matlab_round(pf["Of"] * SCALE_100K, 2),

        # Mortalidades anuales por cada 100 000 habitantes.
        "mm_100mil": matlab_round(pm["mm"] * SCALE_100K, 2),
        "mf_100mil": matlab_round(pf["mf"] * SCALE_100K, 2),
        "mfAs_100mil": matlab_round(pf["mfAs"] * SCALE_100K, 2),
        "mC_100mil": matlab_round(pf["mC"] * SCALE_100K, 2),
        "mCAs_100mil": matlab_round(pf["mCAs"] * SCALE_100K, 2),

        # Mortalidad asociada al CC en porcentaje anual.
        "muC_porcentaje": matlab_round(pf["muC"] * 100, 2),

        # Tasas totales de salida en porcentaje anual.
        "dm_tesis": matlab_round(pm["dm"] * 100, 2),
        "df_tesis": matlab_round(pf["df"] * 100, 2),
        "d_tesis": matlab_round(pf["d"] * 100, 2),
    }

# # END # #