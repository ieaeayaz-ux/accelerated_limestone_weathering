import numpy as np
from scipy.optimize import brentq

# Standard 25 C constants
pKH = 1.47
pK1 = 6.35
pK2 = 10.33
pKsp = 8.48
pKw = 14.0

KH = 10**(-pKH)
K1 = 10**(-pK1)
K2 = 10**(-pK2)
Ksp = 10**(-pKsp)
Kw = 10**(-pKw)

# Air-equilibrium constants
P_AIR = 0.00042  # atm, about 420 ppm CO2
M_CO2 = 44.01    # g/mol


def reactor_equilibrium(p_co2):
    """
    Solver 1: equilibrium of pure water with calcite at fixed pCO2.

    Returns:
        pH, [Ca2+] mol/L, DIC mol/L, alkalinity eq/L
    """
    co2_star = KH * p_co2

    def charge_balance(pH):
        H = 10**(-pH)
        hco3 = K1 * co2_star / H
        co3 = K1 * K2 * co2_star / H**2
        ca = Ksp / co3
        oh = Kw / H

        return H + 2 * ca - oh - hco3 - 2 * co3

    pH = brentq(charge_balance, 4, 11)

    H = 10**(-pH)
    hco3 = K1 * co2_star / H
    co3 = K1 * K2 * co2_star / H**2
    ca = Ksp / co3
    oh = Kw / H

    dic = co2_star + hco3 + co3
    alkalinity = hco3 + 2 * co3 + oh - H

    return pH, ca, dic, alkalinity


def degas_no_precipitation(ca_fixed, p_air=P_AIR):
    """
    Solver 2: degas reactor effluent to atmospheric CO2.
    Calcium is held fixed; no calcite precipitation is allowed.

    Input:
        ca_fixed: calcium concentration leaving the reactor, mol/L

    Returns:
        pH, DIC mol/L, alkalinity eq/L, SI,
        stored CO2 mmol/L, stored CO2 kg/m3, charge-balance residual
    """
    # Dissolved CO2 is fixed by equilibrium with air
    co2_star = KH * p_air

    def charge_balance(pH):
        H = 10**(-pH)
        hco3 = K1 * co2_star / H
        co3 = K1 * K2 * co2_star / H**2
        oh = Kw / H

        # Calcium is fixed; Ksp is not imposed during degassing
        return H + 2 * ca_fixed - oh - hco3 - 2 * co3

    try:
        pH = brentq(charge_balance, 4, 12)
    except ValueError:
        print("No sign change in pH bracket.")
        print("f(4) =", charge_balance(4))
        print("f(12) =", charge_balance(12))
        raise

    # Recompute species at the root pH
    H = 10**(-pH)
    hco3 = K1 * co2_star / H
    co3 = K1 * K2 * co2_star / H**2
    oh = Kw / H

    dic = co2_star + hco3 + co3
    alkalinity = hco3 + 2 * co3 + oh - H

    # Calcite saturation is checked, not enforced
    saturation_index = np.log10(ca_fixed * co3 / Ksp)

    # Gas-derived carbon retained after degassing
    stored_co2_mol_L = dic - ca_fixed
    stored_co2_mmol_L = stored_co2_mol_L * 1000
    stored_co2_kg_m3 = stored_co2_mol_L * M_CO2

    residual = charge_balance(pH)

    return pH, dic, alkalinity, saturation_index, stored_co2_mmol_L, stored_co2_kg_m3, residual


# Reactor pressures
reactor_pressures = [0.00042, 0.01, 0.1, 1.0]

header = (
    f"{'pCO2':>10} {'pH reactor':>12} {'DIC reactor':>13} "
    f"{'pH degassed':>13}
