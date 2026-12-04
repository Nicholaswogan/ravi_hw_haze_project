import argparse
from hashlib import file_digest
import os
from pathlib import Path
from shutil import copyfileobj
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np
from photochem.utils import stars, zahnle_rx_and_thermo_files

THISFILE = os.path.dirname(os.path.abspath(__file__))
PEACOCK_RECORD = 'https://zenodo.org/api/records/22001080/files'
PEACOCK_SOURCES = {
    'k': ('GL183', 'c43d5a75e8374376760b59371a79c7a5'),  # HD 32147
    'f': ('iotaHor', '735541d74ff5ee3c05e41f3899ea2d0b'),  # HD 17051
}

def stellar_spectra():

    stellar_fluxes = [1361.0*1.0, 1361.0*0.75]
    labels = ['', '_0.75']
    for i,stellar_flux in enumerate(stellar_fluxes):
        # K star
        stars.muscles_spectrum(
            star_name='HD85512',
            outputfile=os.path.join(THISFILE, f'input/kstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )

        # G star
        stars.solar_spectrum(
            outputfile=os.path.join(THISFILE, f'input/gstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )

        # F star
        stars.muscles_spectrum(
            star_name='WASP-17',
            outputfile=os.path.join(THISFILE, f'input/fstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )


def peacock_spectrum_path(star, label=''):
    return Path(THISFILE) / 'input' / f'{star}star_peacock{label}.txt'


def _download_peacock_spectrum(target, checksum, cache_dir):
    filename = f'{target}_APEC_PHOENIX_HST_spectrum_native_res.fits'
    cached = cache_dir / filename
    if cached.exists():
        with cached.open('rb') as stream:
            if file_digest(stream, 'md5').hexdigest() == checksum:
                return cached

    cache_dir.mkdir(parents=True, exist_ok=True)
    url = f'{PEACOCK_RECORD}/{filename}/content'
    with TemporaryDirectory(dir=cache_dir) as tmpdir:
        downloaded = Path(tmpdir) / filename
        with urlopen(url, timeout=60) as response, downloaded.open('wb') as stream:
            copyfileobj(response, stream)
        with downloaded.open('rb') as stream:
            if file_digest(stream, 'md5').hexdigest() != checksum:
                raise ValueError(f'Zenodo checksum mismatch for {filename}')
        downloaded.replace(cached)
    return cached


def _read_peacock_spectrum(filename):
    from astropy.io import fits

    with fits.open(filename, memmap=False) as hdus:
        data = hdus[1].data
        wavelength = np.asarray(data['WAVELENGTH'], dtype=float)
        flux = np.asarray(data['FLUX_DENSITY'], dtype=float)
    if not np.all(np.isfinite(wavelength) & np.isfinite(flux) & (wavelength > 0)):
        raise ValueError(f'Invalid wavelength or flux in {filename}')

    # The FITS products contain overlapping spectral blocks. Use the later
    # block throughout each overlap, as in the HWO library comparison.
    breaks = np.flatnonzero(np.diff(wavelength) <= 0) + 1
    merged_wavelength, merged_flux = np.empty(0), np.empty(0)
    for wave_block, flux_block in zip(np.split(wavelength, breaks), np.split(flux, breaks), strict=True):
        keep = np.searchsorted(merged_wavelength, wave_block[0])
        merged_wavelength = np.concatenate((merged_wavelength[:keep], wave_block))
        merged_flux = np.concatenate((merged_flux[:keep], flux_block))

    # Convert Angstrom to nm and surface erg cm^-2 s^-1 Angstrom^-1 to mW m^-2 nm^-1.
    return merged_wavelength / 10.0, merged_flux * 10.0


def peacock_spectra():
    """Generate separate HD 32147 and iota Hor inputs at 1.0 and 0.75 S0."""
    cache_dir = Path(THISFILE) / 'results/scratch/peacock_spectra'
    for star, (target, checksum) in PEACOCK_SOURCES.items():
        filename = _download_peacock_spectrum(target, checksum, cache_dir)
        wavelength, flux = _read_peacock_spectrum(filename)
        # The published SED already extends through the infrared and radio.
        wavelength, flux = stars.rebin_to_needed_resolution(wavelength, flux)
        if not np.all(np.isfinite(flux) & (flux >= 0)) or not np.any(flux > 0):
            raise ValueError(f'Invalid rebinned flux for {filename}')
        for label, insolation in (('', 1361.0), ('_0.75', 0.75 * 1361.0)):
            output = peacock_spectrum_path(star, label)
            stars.save_photochem_spectrum(
                wavelength, flux.copy(), output, stellar_flux=insolation,
            )
            print(f'Saved {output}')


def main():

    # Photochemical network
    zahnle_rx_and_thermo_files(
        atoms_names=['H','N','O','C'],
        rxns_filename=os.path.join(THISFILE, 'input/zahnle_HNOC.yaml'),
        thermo_filename=None
    )

    stellar_spectra()
    peacock_spectra()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='Prepare the photochemical grid inputs.')
    parser.add_argument('--peacock', action='store_true',
                        help='Generate only the Peacock HD 32147 and iota Hor spectra.')
    args = parser.parse_args()
    if args.peacock:
        peacock_spectra()
    else:
        main()
