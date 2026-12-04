from photochem.extensions import coupled

import pickle
import numpy as np

def modern_earth_like_eddy(pressure, tropopause_pressure=0.295):
    """Compute an Earth-inspired piecewise eddy diffusion profile.

    Parameters
    ----------
    pressure : float or array_like
        Positive pressure in bar.
    tropopause_pressure : float, optional
        Positive pressure of the first knot in bar. Default is Earth's
        reference pressure at 9 km rounded to 0.295 bar.

    Returns
    -------
    float or numpy.ndarray
        Eddy diffusion coefficient Kzz in cm2/s, matching the input shape.

    Notes
    -----
    Linear in log10 pressure and log10 Kzz between Earth reference levels
    at 9, 18, and 50 km; constant outside them. Kzz at these knots is
    1e5, 3900, and 112000 cm2/s (Massie & Hunten, 1981). Pressure ratios
    come from CIRA-86 at 45 N. Changing tropopause_pressure shifts all knots
    while preserving these ratios. No reference files are read.
    """
    pressure = np.asarray(pressure, dtype=float)
    if np.any(~np.isfinite(pressure)) or np.any(pressure <= 0):
        raise ValueError('pressure must be finite and positive, in bar')
    if not np.isfinite(tropopause_pressure) or tropopause_pressure <= 0:
        raise ValueError('tropopause_pressure must be finite and positive, in bar')
    p1 = float(tropopause_pressure)
    p2 = p1 * 0.24371462
    p3 = p1 * 0.00234042
    # Flat troposphere; declining lower-stratospheric branch; rising upper
    # branch; flat extrapolation above the last reference level.
    logp = np.log10(pressure)
    logk = np.full_like(pressure, 5.)
    lower = (pressure < p1) & (pressure >= p2)
    upper = (pressure < p2) & (pressure > p3)
    logk[lower] = 5. + (np.log10(3900.) - 5.) * (
        (logp[lower] - np.log10(p1)) / np.log10(p2 / p1))
    logk[upper] = np.log10(3900.) + np.log10(112000. / 3900.) * (
        (logp[upper] - np.log10(p2)) / np.log10(p3 / p2))
    logk[pressure <= p3] = np.log10(112000.)
    result = 10.**logk
    return float(result) if result.ndim == 0 else result

def _set_calibration_particle_radii(guess):
    # The coupled solver restores radii from the guess before running chemistry.
    state = guess['photochem']
    radii = state['particle_radius']
    particle_names = state['species_names'][:radii.shape[0]].astype(str)
    radii[:] = 1.e-4  # cm, including HCaer1 through HCaer3
    radii[np.isin(particle_names, ('H2Oaer', 'CO2aer'))] = 1.e-2

def modern_earth_calibration(from_file=False, save_file=True):
    """This run demonstrates that a albedo of 0.282 with a modern Earth setup
    gets the surface temperature, O3 column and CH4 surface concentrations about
    right. This motivates the use of 0.282 albedo in the Archean model.
    """

    model = coupled.CoupledPhotochemistryClimate(
        mechanism_file='input/zahnle_HNOC.yaml',
        settings_file='input/settings_modern.yaml',
        flux_file='input/gstar.txt',
    )
    model.pc.var.atol = 1.e-20
    model.pc.var.verbose = 0
    model.pc.var.max_order = 1
    model.c.verbose = False

    # Eddy diffusion
    pressure = np.geomspace(100., 1.e-9, 300)  # bar
    edd = modern_earth_like_eddy(pressure)
    edd_pressure = pressure * 1.e6  # dyn/cm2

    guess = model.initial_guess(
        edd=edd,
        edd_pressure=edd_pressure,
        target_pressure=0.01,
    )
    if from_file:
        with open('results/modern.pkl','rb') as f:
            guess = pickle.load(f)
    else:

        # Eddy diffusion
        pressure = np.geomspace(100., 1.e-9, 300)  # bar
        edd = modern_earth_like_eddy(pressure)
        edd_pressure = pressure * 1.e6  # dyn/cm2

        guess = model.initial_guess(
            edd=edd,
            edd_pressure=edd_pressure,
            target_pressure=0.01,
        )

    _set_calibration_particle_radii(guess)
    converged = model.find_steady_state(
        initial_guess=guess,
        solver_options={'verbose': True},
    )
    print(f'Model converged: {converged}')
    print(f'Surface temperature: {model.c.T_surf:.1f} K')

    pc = model.pc
    o3_density = pc.wrk.densities[pc.dat.species_names.index('O3')]
    o3_column_du = np.sum(o3_density * pc.var.dz) / 2.687e16  # molecules/cm2 per DU
    ch4_surface_ppm = pc.mole_fraction_dict()['CH4'][0] * 1.e6
    print(f'Total O3 column: {o3_column_du:.1f} DU')
    print(f'CH4 surface mixing ratio: {ch4_surface_ppm:.3f} ppm')

    if save_file:
        with open('results/modern.pkl', 'wb') as f:
            pickle.dump(model.model_state(), f)

def archean_calibration(from_file=False, save_file=True, save_pt=False):

    model = coupled.CoupledPhotochemistryClimate(
        mechanism_file='input/zahnle_HNOC.yaml',
        settings_file='input/settings_archean_base.yaml',
        flux_file='input/gstar_0.75.txt',
    )
    model.pc.var.atol = 1.e-20
    model.pc.var.verbose = 0
    model.pc.var.max_order = 1
    model.c.verbose = False

    # Set CO2 and CH4
    p_co2 = 0.025e6
    model.pc.set_lower_bc('CO2', bc_type='press', press=p_co2)
    model.pc.set_lower_bc('CH4', bc_type='press', press=p_co2*0.1)

    if from_file:
        with open('results/calibration.pkl','rb') as f:
            guess = pickle.load(f)
    else:

        # Eddy diffusion
        pressure = np.geomspace(100., 1.e-9, 300)  # bar
        edd = modern_earth_like_eddy(pressure)
        edd_pressure = pressure * 1.e6  # dyn/cm2

        guess = model.initial_guess(
            edd=edd,
            edd_pressure=edd_pressure,
            target_pressure=0.01,
        )

    _set_calibration_particle_radii(guess)
    converged = model.find_steady_state(
        initial_guess=guess,
        solver_options={'verbose': True},
    )
    print(f'Model converged: {converged}')
    print(f'Surface temperature: {model.c.T_surf:.1f} K')

    if save_file:
        with open('results/calibration.pkl', 'wb') as f:
            pickle.dump(model.model_state(), f)

    if save_pt:
        if not converged or not model.solver.chemistry_converged:
            raise RuntimeError('Archean calibration must converge before exporting the P-T profile.')
        profile = model.model_state()['coupling']
        np.savetxt(
            'input/nominal_archean_pt.txt',
            np.column_stack((profile['pressure'], profile['temperature'])),
            header='Pressure (dyn/cm^2)    Temperature (K)',
        )

if __name__ == '__main__':
    modern_earth_calibration(from_file=False, save_file=True)
    archean_calibration(from_file=False, save_file=True, save_pt=True)
