
import os
from photochem.utils import settings_file_for_climate, species_file_for_climate, stars
from photochem.utils._format import yaml, FormatSettings_main, MyDumper
from photochem.utils import zahnle_rx_and_thermo_files
from astropy import constants
import urllib.parse
import urllib.request
import zipfile

THISFILE = os.path.dirname(os.path.abspath(__file__))


def stellar_spectra():

    stellar_fluxes = [1361.0*1.0, 1361.0*0.75]
    labels = ['', '_0.75']
    for i,stellar_flux in enumerate(stellar_fluxes):
        # K star
        stars.muscles_spectrum(
            star_name='WASP-43',
            outputfile=os.path.join(THISFILE, f'input/kstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )

        # G star
        stars.solar_spectrum(
            outputfile=os.path.join(THISFILE, f'input/gstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )

        # K star
        stars.muscles_spectrum(
            star_name='WASP-17',
            outputfile=os.path.join(THISFILE, f'input/fstar{labels[i]}.txt'),
            stellar_flux=stellar_flux
        )

def main():

    # Photochemical network
    zahnle_rx_and_thermo_files(
        atoms_names=['H','N','O','C'],
        rxns_filename=os.path.join(THISFILE, 'input/zahnle_HNOC.yaml'),
        thermo_filename=None
    )

    stellar_spectra()

if __name__ == '__main__':
    main()