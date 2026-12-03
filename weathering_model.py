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

# ---------------------------------------------------------------------------
# Net balance per tonne of limestone dissolved
# ---------------------------------------------------------------------------
M_CACO3 = 100.09            # g/mol
RHO_WATER = 1000.0          # kg/m3
G = 9.81                    # m/s2

QUARRY_KG_PER_T = 2.76      # kg CO2e/t crushed limestone, Thai LCA of limestone quarrying
GRIND_KWH_PER_T = 15.4      # kWh/t, wet ball mill, 85 % passing 45 um (Wits pilot testwork)
TRANSPORT_KM = 100          # km quarry to site (assumption)
TRUCK_KG_PER_TKM = 0.062    # kg CO2e/tkm, articulated road freight (assumed; HBEFA framework)
GRID_KG_PER_KWH = 0.344     # kg CO2/kWh, German electricity consumption, UBA estimate 2025
PUMP_HEAD_M = 10.0          # m (assumption)
PUMP_EFF = 0.7              # pump efficiency (assumption)
# Not included: energy to capture and compress the point-source CO2.


def net_balance(p_co2):
    """
    Gross storage, emissions and net balance per tonne of limestone
    dissolved in the reactor at CO2 pressure p_co2 (atm).

    Upper bound: degassed effluent, no calcite reprecipitation.
    Lower bound: excess calcite reprecipitates to equilibrium with air.
    All results in kg CO2e per tonne of limestone dissolved.
    """
    # Reactor and degassing
    _, ca, _, _ = reactor_equilibrium(p_co2)
    _, dic_d, _, _, _, _, _ = degas_no_precipitation(ca)
    _, ca_air, dic_air, _ = reactor_equilibrium(P_AIR)

    stored_upper_mol_m3 = (dic_d - ca) * 1000          # mol/L -> mol/m3
    stored_lower_mol_m3 = (dic_air - ca_air) * 1000

    # Water volume needed to dissolve one tonne of limestone
    caco3_kg_per_m3 = ca * M_CACO3                       # mol/L * g/mol = g/L = kg/m3
    water_m3_per_t = 1000.0 / caco3_kg_per_m3

    # Gross storage per tonne
    gross_upper = stored_upper_mol_m3 * M_CO2 / 1000 * water_m3_per_t
    gross_lower = stored_lower_mol_m3 * M_CO2 / 1000 * water_m3_per_t

    # Emissions per tonne
    quarry = QUARRY_KG_PER_T
    grind = GRIND_KWH_PER_T * GRID_KG_PER_KWH
    transport = TRANSPORT_KM * TRUCK_KG_PER_TKM
    pump_kwh_per_m3 = RHO_WATER * G * PUMP_HEAD_M / PUMP_EFF / 3.6e6
    pump = pump_kwh_per_m3 * water_m3_per_t * GRID_KG_PER_KWH
    emissions = quarry + grind + transport + pump

    return {
        "water_m3_per_t": water_m3_per_t,
        "gross_upper": gross_upper,
        "gross_lower": gross_lower,
        "quarry": quarry,
        "grind": grind,
        "transport": transport,
        "pump": pump,
        "emissions": emissions,
        "net_upper": gross_upper - emissions,
        "net_lower": gross_lower - emissions,
        "eff_upper": (gross_upper - emissions) / gross_upper,
        "eff_lower": (gross_lower - emissions) / gross_lower,
    }


if __name__ == "__main__":
    reactor_pressures = [0.00042, 0.01, 0.1, 1.0]

    # Lower bound: after full calcite reprecipitation the water returns to
    # calcite equilibrium at air pCO2, i.e. solver 1 at P_AIR,
    # whatever the reactor pressure was.
    _, ca_air, dic_air, _ = reactor_equilibrium(P_AIR)
    stored_full_ppt_kg_m3 = (dic_air - ca_air) * M_CO2

    header = (
        f"{'pCO2 atm':>9} {'pH reac':>8} {'DIC reac mM':>12} "
        f"{'pH degas':>9} {'DIC degas mM':>13} {'Alk before':>11} "
        f"{'Alk after':>10} {'SI':>6} {'stored mM':>10} "
        f"{'kg CO2/m3':>10} {'full ppt kg/m3':>15}"
    )
    print(header)

    for p_co2 in reactor_pressures:
        pH_r, ca, dic_r, alk_r = reactor_equilibrium(p_co2)
        pH_d, dic_d, alk_d, si, stored_mM, stored_kg, resid = degas_no_precipitation(ca)

        print(
            f"{p_co2:>9.5f} {pH_r:>8.2f} {dic_r * 1000:>12.2f} "
            f"{pH_d:>9.2f} {dic_d * 1000:>13.2f} {alk_r * 1000:>11.3f} "
            f"{alk_d * 1000:>10.3f} {si:>6.2f} {stored_mM:>10.2f} "
            f"{stored_kg:>10.3f} {stored_full_ppt_kg_m3:>15.3f}"
        )

    print()
    print("Net balance per tonne of limestone dissolved (kg CO2e/t)")
    print(
        f"{'pCO2 atm':>9} {'water m3/t':>11} {'pump':>7} {'other':>7} {'emis':>7} "
        f"{'gross up':>9} {'net up':>8} {'eff up':>7} "
        f"{'gross low':>10} {'net low':>8} {'eff low':>8}"
    )
    for p_co2 in [0.01, 0.1, 1.0]:
        b = net_balance(p_co2)
        other = b["quarry"] + b["grind"] + b["transport"]
        print(
            f"{p_co2:>9.2f} {b['water_m3_per_t']:>11.0f} {b['pump']:>7.1f} {other:>7.1f} "
            f"{b['emissions']:>7.1f} {b['gross_upper']:>9.1f} {b['net_upper']:>8.1f} "
            f"{b['eff_upper']:>7.0%} {b['gross_lower']:>10.1f} {b['net_lower']:>8.1f} "
            f"{b['eff_lower']:>8.0%}"
        )

    # Figure: net balance across reactor pressures
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    pressures = np.logspace(-2, 0, 40)
    rows = [net_balance(p) for p in pressures]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(pressures, [r["net_upper"] for r in rows], label="Net, no reprecipitation (upper bound)")
    ax.plot(pressures, [r["net_lower"] for r in rows], label="Net, full reprecipitation (lower bound)")
    ax.plot(pressures, [r["emissions"] for r in rows], "--", label="Process emissions")
    ax.axhline(0, color="grey", linewidth=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("Reactor CO$_2$ pressure (atm)")
    ax.set_ylabel("kg CO$_2$e per tonne limestone dissolved")
    ax.set_title("Net CO$_2$ balance of accelerated limestone weathering")
    ax.legend(frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig("net_balance.png", dpi=200)
    print("Figure saved as net_balance.png")
