"""Export the three nominal Archean atmospheres for ExoCAM-CARMA."""

from shutil import copy2

import numpy as np

from photochemical_grid import GRID_FILE, ROOT, STAR_FILES, haze_production, load_case

OUTPUT_DIR = ROOT / 'for_eric'
CASE_RATIOS = {'k': 10.0**-1.2, 'g': 0.1, 'f': 10.0**-0.4}


def main():
    cases = {}
    for star, ratio in CASE_RATIOS.items():
        pc, status = load_case(GRID_FILE, star, ratio)
        if status != 'converged':
            raise ValueError(f'{star.upper()} at CH4/CO2={ratio:.8g}: {status}')

        column_rate, haze = haze_production(pc)
        # Photochem lists particles first and ends with the hv and M placeholders.
        first_gas = pc.dat.np
        gas_names = pc.dat.species_names[first_gas:-2]
        gas_densities = pc.wrk.usol[first_gas:first_gas + len(gas_names)]
        mixing_ratios = np.maximum(gas_densities / pc.wrk.density, 0.0)

        pressure_bar = haze['pressure_dyn_cm2'] * 1.e-6
        production = haze['production_g_cm3_s']
        columns = np.column_stack((
            haze['altitude_cm'] * 1.e-5,
            pressure_bar,
            pc.var.temperature,
            mixing_ratios.T,
            production,
        ))
        header = ' '.join([
            'altitude_km', 'pressure_bar', 'temperature_K',
            *gas_names, 'haze_production_g_cm-3_s-1',
        ])
        cases[star] = (columns, header, column_rate, pressure_bar[np.argmax(production)])

    OUTPUT_DIR.mkdir(exist_ok=True)
    for star, (columns, header, column_rate, peak_pressure) in cases.items():
        np.savetxt(OUTPUT_DIR / f'{star}star_atmosphere.txt', columns,
                   fmt='%.12e', header=header)
        spectrum = STAR_FILES[star]
        copy2(spectrum, OUTPUT_DIR / spectrum.name)
        print(f'{star.upper()}  CH4/CO2={CASE_RATIOS[star]:.8g}  '
              f'haze={column_rate:.6e} g/cm^2/s  peak={peak_pressure:.6e} bar')


if __name__ == '__main__':
    main()
