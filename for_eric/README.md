# Nominal Archean inputs for ExoCAM-CARMA

Generate the three atmosphere files and copy the matching stellar spectra by running `python export_for_eric.py` from the repository root in the `haze2` environment. The exporter uses the converged states in `results/photochemical_grid.h5`.

## Stellar spectra

All three spectra were processed by `input_files.py` and scaled to the same bolometric irradiance, 0.75 times the modern solar constant (1020.75 W m⁻²). The files are the exact inputs used by Photochem. The two columns are wavelength in nm and spectral irradiance in mW m⁻² nm⁻¹.

| Stellar type | Star | Spectrum file | Source |
| --- | --- | --- | --- |
| K | HD 32147 (GL 183) | `kstar_peacock_0.75.txt` | Peacock et al. HWO spectral library, observations and models ([Zenodo archive](https://doi.org/10.5281/zenodo.22001080)) |
| G | Sun | `gstar_0.75.txt` | Reference solar spectrum from Photochem 0.9.3's `solar_spectrum` utility |
| F | WASP-17 | `fstar_0.75.txt` | MUSCLES spectrum via Photochem 0.9.3's `muscles_spectrum` utility |

## Photochemical simulations

These are steady-state Photochem 0.9.3 runs with a common prescribed nominal Archean pressure–temperature profile from `calibration.py`, a CO₂ surface partial pressure of 0.025 bar, and a prescribed CH₄ surface partial pressure. Each selected run is near the onset of strong haze production for its spectrum.

| Quantity | K | G | F |
| --- | ---: | ---: | ---: |
| Atmosphere file | `kstar_atmosphere.txt` | `gstar_atmosphere.txt` | `fstar_atmosphere.txt` |
| Surface CH₄/CO₂ partial-pressure ratio | 0.063096 | 0.100000 | 0.398107 |
| Photochem column haze production (g cm⁻² s⁻¹) | 1.170e-13 | 1.127e-13 | 1.076e-13 |
| Pressure at peak volumetric haze production (bar) | 1.642e-6 | 9.333e-7 | 2.171e-8 |

The atmosphere files are whitespace-delimited with a header beginning with `#`. Each row is a model layer center. The first three columns give altitude in km, pressure in bar, and temperature in K. The gas columns give dimensionless volume mixing ratios relative to total gas, including water vapor. The export clips tiny negative solver residuals in the gas mixing ratios to zero. The last column gives the sum of HCaer1, HCaer2, and HCaer3 chemical production in g cm⁻³ s⁻¹. The column rates above are the layer-thickness-weighted integrals of those profiles.

### Recommended GCM haze source

Use **2e-14, 2e-13, and 2e-12 g cm⁻² s⁻¹** for each star. The absolute Photochem rates are uncertain, so these runs bracket the estimated source across two decades. Treat the rates as column inputs on the illuminated hemisphere and set production to zero on the nightside. With a uniform source on the dayside, the global mean is half the specified column rate.

For a parameterized source, evaluate a Gaussian in log₁₀(pressure) centered at the peak pressure in the table, with a standard deviation of 0.5 dex. Use it as a shape for volumetric production and normalize it using the GCM layer thicknesses so that the sum of layer mass inputs equals the chosen column rate. If the peak lies above the GCM lid, inject the prescribed column mass input into the top layer. The exported Photochem profile can be used to compare the parameterized shape against the original source.
