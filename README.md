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

Net balance inputs (per tonne of limestone dissolved):
- Quarrying and crushing: 2.76 kg CO2e/t (LCA of limestone quarrying in Thailand; a German quarry may differ)
- Fine grinding: 15.4 kWh/t, wet ball mill, 85 % passing 45 um (pilot-scale testwork, University of the Witwatersrand)
- Transport: 100 km by road at 0.062 kg CO2e/tkm (assumed; HBEFA is the reference framework for German road freight)
- Pumping: 10 m head, 70 % pump efficiency
- Electricity: 0.344 kg CO2/kWh (Umweltbundesamt estimate for German electricity consumption, 2025)
- Not included: energy to capture and compress the point-source CO2

## CO2 source and what the result may be called
The model assumes fossil or limestone-derived point-source CO2, for example from a lime or cement plant. Dissolving limestone with that CO2 avoids an emission; it does not remove already-emitted carbon from the air. The results are therefore reported as gross CO2 stored and net emissions avoided, not as net removal. Only demonstrably biogenic or atmospheric CO2 could support a removal claim, and that claim would still have to account for calcite reprecipitation.

## Run
pip install -r requirements.txt
python weathering_model.py

## Key result

At a reactor CO2 pressure of 1 atm, the model predicts an upper-bound CO2 storage of about 0.244 kg CO2 per m3 of water after degassing, if no calcite precipitates. If the discharged water fully re-equilibrates with air and all excess calcite precipitates, the lower-bound durable storage is about 0.022 kg CO2 per m3 of water.

The lower-bound value is the same as natural limestone weathering at atmospheric CO2 and does not depend on the reactor CO2 pressure. This is because, after degassing and complete calcite precipitation, the water returns to the same calcite-saturated equilibrium state regardless of the pressure used in the reactor.

Therefore, durable CO2 storage depends mainly on preventing or limiting calcite reprecipitation after the treated water is discharged. Higher reactor CO2 pressure can increase temporary dissolved inorganic carbon, but it does not by itself guarantee a proportional increase in permanent storage.

## Net balance

![Net balance](net_balance.png)

| Reactor pCO2 (atm) | Water (m3/t) | Emissions (kg CO2e/t) | Net, no reprecipitation | Net, full reprecipitation |
|---|---|---|---|---|
| 0.01 | 7,185 | 110.5 | 315.8 (74 %) | 45.7 (29 %) |
| 0.1 | 3,338 | 59.0 | 348.5 (86 %) | 13.6 (19 %) |
| 1.0 | 1,550 | 35.0 | 343.0 (91 %) | -1.3 (-4 %) |

Percentages are net divided by gross storage.

Pumping is the largest emission term, because one tonne of limestone needs 1,550 to 7,200 m3 of water. Without reprecipitation the process avoids 74 to 91 % of the stored CO2 net. With full reprecipitation, storage per m3 is fixed at the natural air-equilibrium value and pumping alone uses about 60 % of it, so at 1 atm the process emits more than it stores.

Gross storage without reprecipitation is about 86 % of the ideal 1 mol CO2 per mol CaCO3: when the effluent degasses to pH 9.2, part of the bicarbonate converts to carbonate and the balancing CO2 leaves the water.
