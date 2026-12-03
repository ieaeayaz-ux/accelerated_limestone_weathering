# Accelerated limestone weathering: equilibrium and net CO₂ balance model

How much CO₂ can water store as bicarbonate when it dissolves limestone under elevated CO₂ pressure, how much of it stays after the water meets air, and what is left after the emissions of quarrying, grinding, transport and pumping?

$$
\mathrm{CaCO_3 + CO_2 + H_2O \;\longrightarrow\; Ca^{2+} + 2\,HCO_3^-}
$$

## Key results

![Net CO₂ balance per tonne of limestone](net_balance.png)

1. **Durable storage depends on calcite staying dissolved.** At a reactor CO₂ pressure of 1 atm, the degassed effluent stores 0.244 kg CO₂ per m³ of water if no calcite reprecipitates. If excess calcite reprecipitates, storage falls to 0.022 kg CO₂ per m³, the same as natural limestone weathering in air, whatever the reactor pressure.
2. **Pumping decides the net balance.** One tonne of limestone needs 1,550 to 7,200 m³ of water, so pumping is the largest emission term. Without reprecipitation the process stores 343 kg CO₂e net per tonne at 1 atm (91 % of gross). With full reprecipitation it emits slightly more than it stores (−1.3 kg CO₂e per tonne).
3. **Higher reactor pressure has diminishing returns.** Dissolved calcium grows with the cube root of the CO₂ pressure (see Validation), while the cost of supplying CO₂ at higher pressure grows roughly linearly.

| Reactor $p_{\mathrm{CO_2}}$ (atm) | Water (m³/t) | Emissions (kg CO₂e/t) | Net, no reprecipitation | Net, full reprecipitation |
|:---:|---:|---:|---:|---:|
| 0.01 | 7,185 | 110.5 | 315.8 (74 %) | 45.7 (29 %) |
| 0.1 | 3,338 | 59.0 | 348.5 (86 %) | 13.6 (19 %) |
| 1.0 | 1,550 | 35.0 | 343.0 (91 %) | −1.3 (−4 %) |

Net values in kg CO₂e per tonne of limestone dissolved; percentages are net divided by gross storage.

## Method

### Equilibria

| Process | Reaction | Equilibrium | p*K* (25 °C) |
|---|---|---|:---:|
| CO₂ dissolution (Henry) | $\mathrm{CO_2(g) \rightleftharpoons CO_2^*}$ | $[\mathrm{CO_2^*}] = K_H\,p_{\mathrm{CO_2}}$ | 1.47 |
| First dissociation | $\mathrm{CO_2^* + H_2O \rightleftharpoons H^+ + HCO_3^-}$ | $K_1 = \dfrac{[\mathrm{H^+}][\mathrm{HCO_3^-}]}{[\mathrm{CO_2^*}]}$ | 6.35 |
| Second dissociation | $\mathrm{HCO_3^- \rightleftharpoons H^+ + CO_3^{2-}}$ | $K_2 = \dfrac{[\mathrm{H^+}][\mathrm{CO_3^{2-}}]}{[\mathrm{HCO_3^-}]}$ | 10.33 |
| Calcite solubility | $\mathrm{CaCO_3(s) \rightleftharpoons Ca^{2+} + CO_3^{2-}}$ | $K_{sp} = [\mathrm{Ca^{2+}}][\mathrm{CO_3^{2-}}]$ | 8.48 |
| Water | $\mathrm{H_2O \rightleftharpoons H^+ + OH^-}$ | $K_w = [\mathrm{H^+}][\mathrm{OH^-}]$ | 14.0 |

$\mathrm{CO_2^*}$ combines dissolved CO₂ and H₂CO₃. The system is closed by the charge balance:

$$
[\mathrm{H^+}] + 2[\mathrm{Ca^{2+}}] = [\mathrm{OH^-}] + [\mathrm{HCO_3^-}] + 2[\mathrm{CO_3^{2-}}]
$$

Every species is written as a function of pH, and the charge balance is solved for pH with a bracketing root finder (`scipy.optimize.brentq`).

### Model steps

1. **Reactor:** pure water in equilibrium with calcite at a fixed CO₂ pressure ($K_{sp}$ imposed).
2. **Degassing (upper bound):** calcium held fixed, $\mathrm{CO_2^*}$ brought to air level (420 ppm). Calcite saturation is checked, not imposed. Alkalinity is conserved during degassing, which the model verifies.
3. **Full reprecipitation (lower bound):** calcite precipitates back to saturation at air level. This state is identical to step 1 at 420 ppm, so it does not depend on the reactor pressure.
4. **Net balance:** gross storage and process emissions per tonne of limestone dissolved.

The calcite saturation index after degassing is

$$
\mathrm{SI} = \log_{10}\frac{[\mathrm{Ca^{2+}}][\mathrm{CO_3^{2-}}]}{K_{sp}}
$$

and lies between 1.3 and 3.2 for reactor pressures of 0.01 to 1 atm, so the degassed water is strongly supersaturated.

### Carbon accounting

$$
\mathrm{CO_2\ stored} = \mathrm{DIC} - [\mathrm{Ca^{2+}}]
$$

Each mole of calcite that dissolves adds two moles of dissolved inorganic carbon (DIC), but only the carbon taken from the gas counts as storage; the carbon from calcite was already mineral carbon. Storage without reprecipitation is about 86 % of the ideal 1 mol CO₂ per mol CaCO₃: when the effluent degasses to pH 9.2, part of the bicarbonate converts to carbonate and the balancing CO₂ leaves the water.

### CO₂ source and what the result may be called

The model assumes fossil or limestone-derived point-source CO₂, for example from a lime or cement plant. Dissolving limestone with that CO₂ avoids an emission; it does not remove already-emitted carbon from the air. The results are therefore reported as gross CO₂ stored and net emissions avoided, not as net removal. Only demonstrably biogenic or atmospheric CO₂ could support a removal claim, and that claim would still have to account for calcite reprecipitation.

## Validation

- **Calcite in equilibrium with air (420 ppm):** the model gives $[\mathrm{Ca^{2+}}]$ = 0.49 mmol/L and pH 8.18. Textbook values are about 0.5 mmol/L and pH 8.3; the pH difference comes from the higher CO₂ level used here (textbook values often use about 316 ppm) and from using concentrations instead of activities.
- **Mass and charge conservation:** alkalinity before and after degassing is identical at all pressures, and the charge-balance residual at each root is below 10⁻¹⁶.
- **Analytical check:** above atmospheric pressure, $[\mathrm{Ca^{2+}}]$ grows by a factor of about 2.15 per tenfold increase in CO₂ pressure. This matches the approximation that follows from $2[\mathrm{Ca^{2+}}] \approx [\mathrm{HCO_3^-}]$:

$$
[\mathrm{Ca^{2+}}] \approx \left(\frac{K_1\,K_{sp}\,K_H\,p_{\mathrm{CO_2}}}{4\,K_2}\right)^{1/3}
$$

## Inputs for the net balance

| Term | Value | Source |
|---|---|---|
| Quarrying and crushing | 2.76 kg CO₂e/t | LCA of limestone quarrying in Thailand; a German quarry may differ |
| Fine grinding | 15.4 kWh/t (wet ball mill, 85 % passing 45 µm) | Pilot-scale testwork, University of the Witwatersrand |
| Transport | 100 km by road × 0.062 kg CO₂e/tkm | Assumed; HBEFA is the reference framework for German road freight |
| Pumping | 10 m head, 70 % pump efficiency | Assumed |
| Electricity | 0.344 kg CO₂/kWh | Umweltbundesamt, German electricity consumption, 2025 |

Pumping energy per m³ of water: $E = \dfrac{\rho\,g\,H}{\eta}$.

Not included: energy to capture and compress the point-source CO₂, construction of the plant, and transport of the effluent.

## Limitations

- **Equilibrium only:** real reactors are limited by the dissolution rate, which depends on particle size and residence time.
- **Concentrations instead of activities:** this underestimates calcite solubility at the higher calcium levels reached at high CO₂ pressure; the Davies equation would be the next refinement.
- **Pure water as feed:** river water, seawater or effluent would change the starting alkalinity, DIC and the reprecipitation behaviour.
- **Bounds, not a prediction:** the real outcome lies between the two bounds; how much calcite reprecipitates after discharge depends on kinetics and dilution, which the model does not include.

## Sources

- Quarrying: [Assessment of environmental impacts of limestone quarrying operations in Thailand](https://www.researchgate.net/publication/321637649_Assessment_of_Environmental_Impacts_of_Limestone_Quarrying_Operations_in_Thailand)
- Grinding: [Pilot-scale limestone grinding testwork, University of the Witwatersrand](https://wiredspace.wits.ac.za/server/api/core/bitstreams/ae83806c-ddfb-412a-8613-7eb925a88f83/content)
- Road freight: [Umweltbundesamt, Texte 108/2025](https://www.umweltbundesamt.de/system/files/medien/11850/publikationen/108_2025_texte.pdf)
- Electricity: [Umweltbundesamt, CO₂-Emissionen pro Kilowattstunde Strom 2025](https://www.umweltbundesamt.de/themen/co2-emissionen-pro-kilowattstunde-strom-2025-nur)

## Run

```bash
pip install -r requirements.txt
python weathering_model.py
```

The script prints the equilibrium and net balance tables and saves `net_balance.png`.

## Author

Işıl Eda Ayaz, M.Sc. Environmental Engineering, Technical University of Munich
