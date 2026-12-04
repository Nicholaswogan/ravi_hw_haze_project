# Reproducing the nominal Archean photochemical grid

Run these commands from the repository root. The baseline uses the checked-in `input/nominal_archean_pt.txt` at 0.75 times modern Earth’s solar irradiance. Start with that pressure–temperature profile to reproduce the reported grid. Internet access is needed to create the environment, retrieve the stellar spectra, and download the HWO target catalog.

## Set up the environment and generate inputs

```sh
conda env create -f environment.yaml
conda activate haze2

python input_files.py
```

This command creates the chemical mechanism and generates the solar, MUSCLES, and Peacock spectra. The baseline uses Peacock HD 32147 (K), the Sun (G), and MUSCLES WASP-17 (F).

## Run the grid and generate the figures and handoff

```sh
mpiexec -n 4 python photochemical_grid.py

python plotting.py
python export_for_eric.py
```

Adjust `4` to the number of MPI ranks available on your machine. For a serial run, use `python photochemical_grid.py`. Wait for the grid to finish before plotting or exporting. The grid writes `results/photochemical_grid.h5`. If interrupted, rerun the same MPI command to finish the missing cases. Use `--retry-failed` to rerun saved cases that failed or did not converge.

The plotting command produces `figures/haze_methane.png` and `figures/hwo_target_temperatures.png`. The exporter writes the three atmosphere profiles and copies the matching spectra into `for_eric/`. See [the handoff README](for_eric/README.md) for file formats and recommended GCM haze inputs.

## Optional calibration

To regenerate the nominal pressure–temperature profile itself, run `python calibration.py` after generating the inputs and before starting a new grid. This reruns the modern and Archean calibrations and overwrites `input/nominal_archean_pt.txt`. Use a fresh grid output if the profile changes, since the HDF5 file records the profile checksum.
