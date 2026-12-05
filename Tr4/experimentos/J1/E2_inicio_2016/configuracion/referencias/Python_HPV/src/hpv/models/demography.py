"""Formulaciones demográficas compartidas; no modifica las tasas centrales."""
from dataclasses import dataclass

DEMOGRAPHY_MODES = ("original", "constant_population", "constant_population_differentiated")


@dataclass(frozen=True)
class EffectiveDemography:
    A_f: float
    A_m: float
    d: float
    df: float
    dm: float


# Rechaza modos desconocidos sin seleccionar una formulación implícita.
def validate_demography_mode(mode):
    if mode not in DEMOGRAPHY_MODES:
        raise ValueError("demography_mode must be one of: " + ", ".join(DEMOGRAPHY_MODES))
    return mode


# Calcula los ingresos y egresos efectivos desde los totales del estado actual.
def effective_demography(p, Nf, Nm, *, Cf=None, demography_mode="original"):
    validate_demography_mode(demography_mode)
    if demography_mode == "original":
        return EffectiveDemography(p.A_f, p.A_m, p.J_d, p.J_df, p.J_dm)
    if demography_mode == "constant_population_differentiated":
        if Cf is None:
            raise ValueError("Cf from the current state is required for differentiated demography.")
        return EffectiveDemography(p.J_df*(Nf-Cf)+p.J_d*Cf,
                                   p.J_dm*Nm, p.J_d, p.J_df, p.J_dm)
    return EffectiveDemography(p.J_df*Nf, p.J_dm*Nm, p.J_df, p.J_df, p.J_dm)
