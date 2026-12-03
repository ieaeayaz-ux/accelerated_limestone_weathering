# Accelerated limestone weathering: equilibrium model

How much CO2 can water store as bicarbonate when it dissolves limestone under elevated CO2 pressure, and how much of it stays after the water meets air?

Main reaction: CaCO3 + CO2 + H2O -> Ca2+ + 2 HCO3-

## Equilibria used
Henry's law (CO2 gas to CO2*), first and second carbonate dissociation (K1, K2), calcite solubility (Ksp), water dissociation (Kw), and the charge balance.

## Model steps
1. Reactor: water in equilibrium with calcite at a fixed CO2 pressure (Ksp imposed).
2. Degassing: calcium held fixed, CO2* brought to air level (420 ppm); calcite saturation checked, not imposed (upper bound).
3. Full reprecipitation: calcite precipitates back to saturation at air level, which equals step 1 at 420 ppm (lower bound).

Stored CO2 = DIC - [Ca2+] (only the carbon taken from the gas counts; the carbon from calcite was already mineral carbon).

## Assumptions
25 C, concentrations instead of activities, pure water as starting point, equilibrium only (no dissolution kinetics).

## Run
pip install -r requirements.txt
python weathering_model.py

## Key result

At a reactor CO2 pressure of 1 atm, the model predicts an upper-bound CO2 storage of about 0.244 kg CO2 per m3 of water after degassing, if no calcite precipitates. If the discharged water fully re-equilibrates with air and all excess calcite precipitates, the lower-bound durable storage is about 0.022 kg CO2 per m3 of water.

The lower-bound value is the same as natural limestone weathering at atmospheric CO2 and does not depend on the reactor CO2 pressure. This is because, after degassing and complete calcite precipitation, the water returns to the same calcite-saturated equilibrium state regardless of the pressure used in the reactor.

Therefore, durable CO2 storage depends mainly on preventing or limiting calcite reprecipitation after the treated water is discharged. Higher reactor CO2 pressure can increase temporary dissolved inorganic carbon, but it does not by itself guarantee a proportional increase in permanent storage.
