
# Accelerated limestone weathering: equilibrium and net CO2 balance model

How much CO2 can water store as bicarbonate when it dissolves limestone under elevated CO2 pressure, how much of it stays after the water meets air, and what is left after the emissions of quarrying, grinding, transport and pumping?

Main reaction: CaCO3 + CO2 + H2O -> Ca2+ + 2 HCO3-

## Key results

![Net balance](net_balance.png)

1. **Durable storage depends on calcite staying dissolved.** At a reactor CO2 pressure of 1 atm, the degassed effluent stores 0.244 kg CO2 per m3 of water if no calcite reprecipitates. If excess calcite reprecipitates, storage falls to 0.022 kg CO2 per m3, the same as natural limestone weathering in air, whatever the reactor pressure.
2. **Pumping decides the net balance.** One tonne of limestone needs 1,550 to 7,200 m3 of water, so pumping is the largest emission term. Without reprecipitation the process stores 343 kg CO2e net per tonne at 1 atm (91 % of gross). With full reprecipitation it emits slightly more than it stores (-1.3 kg CO2e per tonne).
3. **Higher reactor pressure has diminishing returns.** Dissolved calcium grows with the cube root of the CO2 pressure (see Validation), while the cost of supplying CO2 at higher pressure grows roughly linearly.

| Reactor pCO2 (atm) | Water (m3/t) | Emissions (kg CO2e/t) | Net, no reprecipitation | Net, full reprecipitation |
|---|---|---|---|---|
| 0.01 | 7,185 | 110.5 | 315.8 (74 %) | 45.7 (29 %) |
| 0.1 | 3,338 | 59.0 | 348.5 (86 %) | 13.6 (19 %) |
| 1.0 | 1,550 | 35.0 | 343.0 (91 %) | -1.3 (-4 %) |

Net values in kg CO2e per tonne of limestone dissolved; percentages are net divided by gross storage.

## Method

### Equilibria
Henry's law (CO2 gas to CO2*), first and second carbonate dissociation (K1, K2), calcite solubility (Ksp), water dissociation (Kw), closed by the charge balance. Each state is solved for pH with a bracketing root finder (`scipy.optimize.brentq`); all other species follow from pH.

### Model steps
1. **Reactor:** pure water in equilibrium with calcite at a fixed CO2 pressure (Ksp imposed).
2. **Degassing (upper bound):** calcium held fixed, CO2* brought to air level (420 ppm); calcite saturation is checked, not imposed. Alkalinity is conserved during degassing, which the model verifies.
3. **Full reprecipitation (lower bound):** calcite precipitates back to saturation at air level. This state is identical to step 1 at 420 ppm, so it does not depend on the reactor pressure.
4. **Net balance:** gross storage and process emissions per tonne of limestone dissolved.

### Carbon accounting
Stored CO2 = DIC - [Ca2+]. Each mole of calcite that dissolves adds two moles of DIC, but only the carbon taken from the gas counts as storage; the carbon from calcite was already mineral carbon.

Storage without reprecipitation is about 86 % of the ideal 1 mol CO2 per mol CaCO3: when the effluent degasses to pH 9.2, part of the bicarbonate converts to carbonate and the balancing CO2 leaves the water.

### CO2 source and what the result may be called
The model assumes fossil or limestone-derived point-source CO2, for example from a lime or cement plant. Dissolving limestone with that CO2 avoids an emission; it does not remove already-emitted carbon from the air. The results are therefore reported as gross CO2 stored and net emissions avoided, not as net removal. Only demonstrably biogenic or atmospheric CO2 could support a removal claim, and that claim would still have to account for calcite reprecipitation.

## Validation
- Water in equilibrium with calcite and air (420 ppm): the model gives [Ca2+] = 0.49 mmol/L and pH 8.18. The textbook values are about 0.5 mmol/L and pH 8.3; the pH difference comes from the higher CO2 level used here (textbook values often use about 316 ppm) and from using concentrations instead of activities.
- Alkalinity before and after degassing is identical at all pressures, and the charge-balance residual at each root is below 1e-16.
- Above atmospheric pressure, [Ca2+] grows by a factor of about 2.15 per tenfold increase in CO2 pressure. This matches the analytical approximation [Ca2+] = (K1 Ksp KH pCO2 / (4 K2))^(1/3), which follows from 2[Ca2+] = [HCO3-].

## Assumptions and inputs
- 25 C constants: pKH = 1.47, pK1 = 6.35, pK2 = 10.33, pKsp = 8.48, pKw = 14.0
- Concentrations instead of activities, pure water as starting point, equilibrium only (no dissolution kinetics)
- Quarrying and crushing: 2.76 kg CO2e/t (life cycle assessment of limestone quarrying in Thailand; a German quarry may differ)
- Fine grinding: 15.4 kWh/t, wet ball mill, 85 % passing 45 um (pilot-scale testwork, University of the Witwatersrand)
- Transport: 100 km by road at 0.062 kg CO2e/tkm (assumed; HBEFA is the reference framework for German road freight)
- Pumping: 10 m head, 70 % pump efficiency
- Electricity: 0.344 kg CO2/kWh (Umweltbundesamt estimate for German electricity consumption, 2025)

## Limitations
- Equilibrium only: real reactors are limited by the dissolution rate, which depends on particle size and residence time.
- Concentrations instead of activities underestimate calcite solubility at the higher calcium levels reached at high CO2 pressure; the Davies equation would be the next refinement.
- Pure water as feed: river water, seawater or effluent would change the starting alkalinity, DIC and the reprecipitation behaviour.
- The real outcome lies between the two bounds; how much calcite reprecipitates after discharge depends on kinetics and dilution, which the model does not include.
- Not included: energy to capture and compress the point-source CO2, construction of the plant, and transport of the effluent.

## Sources
- Grinding: pilot-scale limestone grinding testwork, University of the Witwatersrand: https://wiredspace.wits.ac.za/server/api/core/bitstreams/ae83806c-ddfb-412a-8613-7eb925a88f83/content
- Road freight framework: Umweltbundesamt, Texte 108/2025: https://www.umweltbundesamt.de/system/files/medien/11850/publikationen/108_2025_texte.pdf
- Quarrying: life cycle assessment of limestone quarrying operations in Thailand: https://www.researchgate.net/publication/321637649_Assessment_of_Environmental_Impacts_of_Limestone_Quarrying_Operations_in_Thailand
- Electricity emission factor: Umweltbundesamt, *CO₂-Emissionen pro Kilowattstunde Strom 2025*. https://www.umweltbundesamt.de/themen/co2-emissionen-pro-kilowattstunde-strom-2025-nur
  

## Run
```
pip install -r requirements.txt
python weathering_model.py
```
The script prints the equilibrium and net balance tables and saves `net_balance.png`.

## Author
Işıl Eda Ayaz, M.Sc. Environmental Engineering, Technical University of Munich
