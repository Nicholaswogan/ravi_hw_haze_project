## CH4/CO2 needed for haze production depends on stellar type

The reason is as described in the proposal. Cool stars have more FUV relative to NUV. FUV promotes hydrocarbon photolysis and growth. Small NUV inhibits production of oxidants from H2O and CO2 photolysis. This can be clearly seen in the (CO2 + H2O photolysis) / (CH4 photolysis) for each stellar type (roughly constant as a function of CH4/CO2 ratio).

A key molecule might be C2H. You can see that when there is NOT haze, then C2H + O => oxidants is quite dominant. When there is haze, C2H + hydrocarbons => haze and hydrocarbons dominate over the atomic O loss.

## Massive CH4 fluxes to make F stars hazy

This is because F stars have tons of NUV promoting H2O and CO2 photolysis that promote CH4 destruction. A dominant CH4 loss is CH4 + OH and CH4 + O. These are massive for the F star and small for the K star.

Also, as describe above hotter starts need a higher CH4/CO2 ratio to make haze.

So both effects combined mean that massive CH4 fluxes would be needed to make F star atmopshere haze. Perhaps around 10x modern Earth's methane flux in our test case.

## What the GCM needs

The GCM needs initial conditions for which to do it simulations.

We are going to choose a single baseline hazy model for each stellar type. We should choose the model that has a high enough CH4/CO2 ratio where haze really starts to form.

Right now I choose
- K star
  - CH4/CO2: 0.06
  - Haze production: 1.2e-13 g/cm^2/s
  - Peak haze production pressure: 1.6e-06 bar
- G star. 
  - CH4/CO2: 0.10
  - Haze production: 1.1e-13 g/cm^2/s
  - Peak haze production pressure: 9.3e-07 bar
- F star. 
  - CH4/CO2: 0.40
  - Haze production: 1.2e-13 g/cm^2/s
  - Peak haze production pressure: 2.2e-08 bar

All of these cases have roughly 4x Titan's haze production rate. Peak haze production altitude move upward in the atmosphere.

I think we give just these numberes to Eric, then he can assume a Gaussian haze production profile with 1-sigma width of 0.5 dex or so. If all pressure are above his model TOA, then he should simply inject into the top of the model domain.

Lets not beleve these haze production rates precicely. The reason is that we don't get it right for Titan. Lavvas has a long literature showing that it is hard for Titan. I think Eric shoud sensitivity test 3 production rates: 2e-14, 2e-13, 2e-12 g/cm^2/s. The bottom end will have a haze production rate the same as Titan's roughly. The middle is close to the haze production rate predicted by Photochem. The high end is close to the high end predicted by Photochem. Simply stated we are doing 1x, 10x and 100x Titan's haze production rate.

So this gives him a baseline of 9 simulations: 3 for each star times 3 for each haze production. He will then consider rotation rates, gravity, obliquity, monomer, and refractive indices. So that is many more simulations.

Eric will need the pressure-temperature and composition profiles for each of these 3 baseline cases. So simply 3 text files + a README.md that describes my thoughs above. He will also need the stellar spectra as well.

