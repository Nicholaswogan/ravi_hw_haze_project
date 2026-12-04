import argparse
from hashlib import sha256
import os
from pathlib import Path
import traceback

import h5py
import numpy as np
from photochem import EvoAtmosphere, EvoAtmosphereState, __version__ as photochem_version
from scipy.constants import Avogadro
from calibration import modern_earth_like_eddy

ROOT = Path(__file__).resolve().parent
MECHANISM_FILE = ROOT / 'input/zahnle_HNOC.yaml'
SETTINGS_FILE = ROOT / 'input/settings_archean_base.yaml'
PT_FILE = ROOT / 'input/nominal_archean_pt.txt'
STAR_FILES = {
    'k': ROOT / 'input/kstar_peacock_0.75.txt',  # HD 32147
    'g': ROOT / 'input/gstar_0.75.txt',  # Sun
    'f': ROOT / 'input/fstar_0.75.txt',  # WASP-17
}
RATIOS = 10.0**np.arange(-2, 0.01, .1)
CO2_PRESSURE = 0.025  # bar
GRID_FILE = ROOT / 'results/photochemical_grid.h5'
SCHEMA_VERSION = 1


def _set_surface_pressures(pc, co2_pressure, ch4_pressure):
    pc.set_lower_bc('CO2', bc_type='press', press=co2_pressure * 1.e6)
    pc.set_lower_bc('CH4', bc_type='press', press=ch4_pressure * 1.e6)


def make_model(flux_file, ch4_to_co2):
    pc = EvoAtmosphere(
        mechanism_file=str(MECHANISM_FILE),
        settings_file=str(SETTINGS_FILE),
        flux_file=str(flux_file),
    )
    pc.var.atol = 1.e-20
    pc.var.verbose = 0
    pc.var.max_order = 1
    pc.var.nsteps_before_giveup = 15_000

    _set_surface_pressures(pc, CO2_PRESSURE, ch4_to_co2 * CO2_PRESSURE)

    return pc


def _model(flux_file, ch4_to_co2):

    pc = make_model(flux_file, ch4_to_co2)

    pressure, temperature = np.loadtxt(PT_FILE, unpack=True)
    edd = modern_earth_like_eddy(pressure * 1.e-6)  # dyn/cm2 to bar

    pc.initialize_atmosphere_p(
        pressure=pressure,
        temperature=temperature,
        edd=edd,
        mix=None,
        particle_radius={
            'H2Oaer': np.full_like(pressure, 1.e-2),
            'CO2aer': np.full_like(pressure, 1.e-2),
        },
        persistent=True,
        tropopause_pressure=-1.0,
        mode=1,
        hydro_pressure=True,
        maintain_toa_pressure=True,
        target_pressure=0.01,
        default_mix=1.0e-40,
        default_particle_radius=1.0e-4
    )

    converged = pc.find_steady_state()
    return converged, pc.model_state().to_dict()


def _run_case(job, star_files=STAR_FILES):
    star, index = job
    try:
        converged, state = _model(star_files[star], RATIOS[index])
    except Exception as error:
        return job, 'error', None, {
            'error_type': type(error).__name__,
            'error_message': str(error).replace('\x00', r'\x00'),
            'traceback': traceback.format_exc().replace('\x00', r'\x00'),
        }
    status = 'converged' if converged else 'not_converged'
    return job, status, state, {}


def _grid_metadata(star_files=STAR_FILES):
    metadata = {
        'schema_version': SCHEMA_VERSION,
        'photochem_version': photochem_version,
        'co2_pressure_bar': CO2_PRESSURE,
        'irradiance_solar': 0.75,
    }
    for path in (MECHANISM_FILE, SETTINGS_FILE, PT_FILE, *star_files.values()):
        metadata[f'sha256:{path.relative_to(ROOT).as_posix()}'] = sha256(path.read_bytes()).hexdigest()
    return metadata


def _validate_grid(grid, metadata, star_files=STAR_FILES):
    for key, value in metadata.items():
        if grid.attrs.get(key) != value:
            raise ValueError(f'Grid metadata mismatch for {key!r} in {grid.filename}')
    if not np.array_equal(grid['axes/ch4_to_co2'][...], RATIOS):
        raise ValueError(f'Grid ratio axis does not match in {grid.filename}')
    if tuple(grid['axes/star'].asstr()[...]) != tuple(star_files):
        raise ValueError(f'Grid stellar axis does not match in {grid.filename}')


def _prepare_grid(grid, metadata, star_files=STAR_FILES):
    if 'schema_version' in grid.attrs:
        _validate_grid(grid, metadata, star_files)
    elif len(grid) or len(grid.attrs):
        raise ValueError(f'Unrecognized grid file: {grid.filename}')
    else:
        grid.create_dataset('axes/ch4_to_co2', data=RATIOS)
        grid.create_dataset('axes/star', data=np.array(list(star_files), dtype='S1'))
        for star in star_files:
            grid.create_group(f'cases/{star}')
        grid.attrs.update(metadata)
    if '_pending' in grid:
        pending = grid['_pending']
        if 'status' in pending.attrs:
            _commit_result(grid, (pending.attrs['star'], pending.attrs['ratio_index']))
        else:
            del grid['_pending']


def _case_path(job):
    star, index = job
    return f'cases/{star}/{index}'


def _commit_result(grid, job):
    path = _case_path(job)
    if path in grid:
        del grid[path]
    grid.move('_pending', path)
    grid.flush()


def _save_result(grid, result, star_files=STAR_FILES):
    job, status, state, errors = result
    star, index = job
    ratio = RATIOS[index]
    group = grid.create_group('_pending')
    group.attrs.update({
        'star': star,
        'ratio_index': index,
        'ch4_to_co2': ratio,
        'spectrum': star_files[star].relative_to(ROOT).as_posix(),
        'co2_pressure_bar': CO2_PRESSURE,
        'ch4_pressure_bar': ratio * CO2_PRESSURE,
        **errors,
    })
    if state is not None:
        snapshot = group.create_group('state')
        for key, value in state.items():
            snapshot.create_dataset(key, data=value)
    group.attrs['status'] = status
    grid.flush()
    _commit_result(grid, job)
    print(f'{star.upper()}  CH4/CO2={ratio:.6g}  {status}', flush=True)


def load_case(filename, star, ratio, *, pc=None, star_files=STAR_FILES):
    """Return a restored atmosphere and its convergence status.

    If supplied, `pc` is updated in place. It must already use the case's
    stellar spectrum, mechanism, and settings. The case's CO2 and CH4
    surface pressures are reapplied before restoring the atmosphere.
    Other boundary conditions and solver settings come from `pc`.
    """
    star = star.lower()
    if star not in star_files:
        raise ValueError(f'Unknown star {star!r}')
    with h5py.File(filename, 'r') as grid:
        _validate_grid(grid, _grid_metadata(star_files), star_files)
        ratios = grid['axes/ch4_to_co2'][...]
        matches = np.flatnonzero(np.isclose(ratios, ratio, rtol=1.e-12, atol=0.0))
        if matches.size != 1:
            raise ValueError(f'CH4/CO2 ratio {ratio} is not on the grid')
        path = _case_path((star, matches[0]))
        if path not in grid:
            raise KeyError(f'No saved case for {star.upper()} at CH4/CO2={ratio}')
        group = grid[path]
        status = group.attrs['status']
        if status == 'error':
            raise RuntimeError(f'{group.attrs["error_type"]}: {group.attrs["error_message"]}')
        state = {key: dataset[...] for key, dataset in group['state'].items()}
        saved_ratio = group.attrs['ch4_to_co2']
        co2_pressure = group.attrs['co2_pressure_bar']
        ch4_pressure = group.attrs['ch4_pressure_bar']

    snapshot = EvoAtmosphereState.from_dict(state)
    if pc is None:
        pc = make_model(star_files[star], saved_ratio)
    else:
        _set_surface_pressures(pc, co2_pressure, ch4_pressure)
    pc.initialize_from_state(snapshot)
    return pc, status


def haze_production(pc):
    """Return the column production in g/cm²/s and its layer-center profile.

    The profile contains altitude_cm, pressure_dyn_cm2, and production_g_cm3_s.
    Production includes chemical formation of HCaer1, HCaer2, and HCaer3.
    """
    names = pc.dat.species_names
    molar_masses = pc.dat.species_mass
    reactions = set(pc.dat.reaction_equations)
    usol = pc.wrk.usol
    production = np.zeros(pc.var.nz)
    for species in ('HCaer1', 'HCaer2', 'HCaer3'):
        rates = pc.production_and_loss(species, usol)
        chemical = [label in reactions for label in rates.production_rx]
        mass_per_molecule = molar_masses[names.index(species)] / Avogadro
        production += rates.production[:, chemical].sum(axis=1) * mass_per_molecule

    column_total = float(np.dot(production, pc.var.dz))
    return column_total, {
        'altitude_cm': pc.var.z,
        'pressure_dyn_cm2': pc.wrk.pressure,
        'production_g_cm3_s': production,
    }


def _dispatch(comm, mpi, grid, jobs, star_files):
    if comm.size == 1:
        for job in jobs:
            _save_result(grid, _run_case(job, star_files), star_files)
        return

    jobs = iter(jobs)
    active = 0
    for rank in range(1, comm.size):
        job = next(jobs, None)
        comm.send(job, dest=rank)
        active += job is not None

    source = mpi.Status()
    while active:
        result = comm.recv(source=mpi.ANY_SOURCE, status=source)
        _save_result(grid, result, star_files)
        job = next(jobs, None)
        comm.send(job, dest=source.Get_source())
        active -= job is None


def main(*, star_files=STAR_FILES, output=GRID_FILE, ratio_indices=range(len(RATIOS)),
         description='Run the fresh-start Archean photochemical grid.'):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument('--output', type=Path, default=output)
    parser.add_argument('--stars', nargs='+', choices=tuple(star_files), default=tuple(star_files))
    parser.add_argument('--ratio-indices', nargs='+', type=int, choices=range(len(RATIOS)),
                        default=ratio_indices)
    parser.add_argument('--retry-failed', action='store_true',
                        help='Rerun saved nonconverged and errored cases from scratch.')
    args = parser.parse_args()

    from mpi4py import MPI

    comm = MPI.COMM_WORLD
    launched_size = max(int(os.environ.get(key, '1')) for key in ('OMPI_COMM_WORLD_SIZE', 'PMI_SIZE'))
    if launched_size > comm.size:
        raise RuntimeError('MPI ranks did not join one communicator. Use the launcher from the mpi4py environment.')
    try:
        if comm.rank != 0:
            while (job := comm.recv(source=0)) is not None:
                comm.send(_run_case(job, star_files), dest=0)
            return

        metadata = _grid_metadata(star_files)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with h5py.File(args.output, 'a') as grid:
            _prepare_grid(grid, metadata, star_files)
            jobs = []
            for star in dict.fromkeys(args.stars):
                for index in dict.fromkeys(args.ratio_indices):
                    job = star, index
                    saved = grid.get(_case_path(job))
                    if saved is None or (args.retry_failed and saved.attrs['status'] != 'converged'):
                        jobs.append(job)
            print(f'Running {len(jobs)} selected cases with {comm.size} MPI ranks.', flush=True)
            _dispatch(comm, MPI, grid, jobs, star_files)
    except (Exception, KeyboardInterrupt):
        if comm.size > 1:
            traceback.print_exc()
            comm.Abort(1)
        raise


if __name__ == '__main__':
    main()
