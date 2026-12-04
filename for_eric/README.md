# Nominal Archean inputs for ExoCAM-CARMA

Handoff version: v0.1.0

## Stellar spectra

This directory contains three stellar spectra as detailed below. All are scale to 0.75 times the modern solar constant (1020.75 W/m^2)

| Stellar type | Star | Spectrum file | Source |
| --- | --- | --- | --- |
| K | HD 32147 (GL 183) | `kstar_peacock_0.75.txt` | Peacock et al. HWO spectral library, observations and models ([Zenodo archive](https://doi.org/10.5281/zenodo.22001080)) |
| G | Sun | `gstar_0.75.txt` | Reference solar spectrum from Photochem 0.9.3's `solar_spectrum` utility |
| F | WASP-17 | `fstar_0.75.txt` | MUSCLES spectrum via Photochem 0.9.3's `muscles_spectrum` utility |

## Photochemical simulations

I have chosen a single representative steady-state Photochen 0.9.3 run for each stellar type (K, G and F). Each atmosphere has 1 bar of N2, 0.025 bar of CO2, various methane levels, and other boundary conditions. I chose each model so that it is roughly the minimum CH4/CO2 ratio required for a large haze production rate. Hotter stars need a larger CH4/CO2 to induce haze production.

| Quantity | K | G | F |
| --- | ---: | ---: | ---: |
| Atmosphere file | `kstar_atmosphere.txt` | `gstar_atmosphere.txt` | `fstar_atmosphere.txt` |
| Surface CH₄/CO₂ partial-pressure ratio | 0.063096 | 0.100000 | 0.398107 |
| Surface CH₄ flux (relative to modern Earth) | 0.32× | 1.56× | 19.1× |
| Photochem column haze production (g cm⁻² s⁻¹) | 1.170e-13 | 1.127e-13 | 1.076e-13 |
| Pressure at peak volumetric haze production (bar) | 1.642e-6 | 9.333e-7 | 2.171e-8 |

The modern Earth reference CH₄ flux is approximately 1.4e11 molecules cm⁻² s⁻¹.

The atmosphere files are whitespace-delimited with a header beginning with `#`. Each row is a model layer center. The first three columns give altitude in km, pressure in bar, and temperature in K. The gas columns give dimensionless volume mixing ratios relative to total gas, including water vapor. The export clips tiny negative solver residuals in the gas mixing ratios to zero. The last column gives the sum of HCaer1, HCaer2, and HCaer3 chemical production in g cm⁻³ s⁻¹. The column rates above are the layer-thickness-weighted integrals of those profiles.

### Recommendations for GCM calculations

I recommend adopting the dry composition in each `*_atmosphere.txt` file. This includes N2, CH4, CO2, C2H6, etc. The GCM can of course compute its own H2O profile.

For haze production I recommend using **2e-14, 2e-13, and 2e-12 g cm⁻² s⁻¹** for each case. The middle value is close to the haze production predicted by Photochem. The lowest value is about Titan's haze production rate, while the highest value is roughly the largest haze production rate predicted by photochem in the limit that CH4/CO2 ratio approaches 1. Stated simply, this is 1x, 10x and 100x Titan's haze production rate. We cannot directly trust the haze production from Photochem. Treat the rates as column inputs on the illuminated hemisphere and set production to zero on the nightside.

I recommend using a parameterize haze production profile for simplicity. Perhaps center the Gaussian at the log10(pressure) in the table above, then use a standard deviation of something like 0.5 dex. Use it as a shape for volumetric production and normalize it using the GCM layer thicknesses so that the sum of layer mass inputs equals the chosen column rate. If the peak lies above the GCM lid, inject the prescribed column mass input into the top layer. The exported Photochem profile (see `*_atmosphere.txt` files) can be used to compare the parameterized shape against the original source.

