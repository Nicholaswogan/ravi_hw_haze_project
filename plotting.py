"""Reproduce figures from the Archean photochemical grid."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import h5py
import numpy as np

from photochemical_grid import GRID_FILE, ROOT, STAR_FILES, haze_production, load_case


HAZE_REFERENCE = 3.e-14  # Titan haze production, g/cm2/s
METHANE_REFERENCE = 1.4e11  # Earth methane flux, molecules/cm2/s
STARS = {
    'k': ('K · HD 32147', 'C0', 'o'),
    'g': ('G · Sun', 'C1', 's'),
    'f': ('F · WASP-17', 'C2', '^'),
}


def column_photolysis_rates(pc):
    """Return column-integrated CH4 and combined CO2 + H2O photolysis rates."""
    equations = pc.dat.reaction_equations
    reactants = np.array([
        equations[index - 1].split('+', 1)[0].strip()
        for index in pc.dat.photonums
    ])
    frequencies = pc.wrk.prates
    densities = pc.wrk.densities
    names = pc.dat.species_names
    dz = pc.var.dz
    rates = {}
    for species in ('CO2', 'H2O', 'CH4'):
        frequency = frequencies[:, reactants == species].sum(axis=1)
        rates[species] = np.dot(frequency * densities[names.index(species)], dz)
    return rates['CH4'], rates['CO2'] + rates['H2O']


C2H_CHANNELS = {
    'O + C2H => CO + CH': ('Atomic O', '-'),
    'C2H + HCN => HCCCN + H': ('HCN → HCCCN', '--'),
    'C2H + C2H2 => C4H2 + H': ('C₂H₂ → C₄H₂', '-.'),
    'C2H + C4H2 => HCaer1 + H': ('C₄H₂ → HCaer1', ':'),
}


def c2h_loss_fractions(pc):
    """Fractions of total chemical C2H loss in the selected channels."""
    rates = pc.production_and_loss('C2H', pc.wrk.usol)
    reactions = set(pc.dat.reaction_equations)
    chemical = {label: rate for label, rate in zip(rates.loss_rx, rates.integrated_loss, strict=True)
                if label in reactions}
    total = sum(chemical.values())
    if total <= 0:
        return np.full(len(C2H_CHANNELS), np.nan)
    return np.array([chemical.get(channel, 0.0) / total for channel in C2H_CHANNELS])


def load_diagnostics(filename, star_files=STAR_FILES):
    with h5py.File(filename, 'r') as saved:
        ratios = saved['axes/ch4_to_co2'][...]
        context = saved.attrs['irradiance_solar'], saved.attrs['co2_pressure_bar']
        converged = {
            star: [int(index) for index, case in saved['cases'][star].items()
                   if case.attrs['status'] == 'converged']
            for star in star_files
        }

    diagnostics = {}
    for star, indices in converged.items():
        haze = np.full(ratios.shape, np.nan)
        methane = np.full(ratios.shape, np.nan)
        photolysis = np.full((len(ratios), 2), np.nan)
        fractions = np.full((len(ratios), len(C2H_CHANNELS)), np.nan)
        pc = None
        for index in sorted(indices):
            pc, _ = load_case(filename, star, ratios[index], pc=pc, star_files=star_files)
            haze[index], _ = haze_production(pc)
            methane[index] = pc.gas_fluxes()[0]['CH4']
            fractions[index] = c2h_loss_fractions(pc)
            photolysis[index] = column_photolysis_rates(pc)
        diagnostics[star] = haze, methane, fractions, photolysis
    return ratios, diagnostics, context


def first_haze_crossing(ratios, haze, methane):
    """Interpolate the first upward crossing between adjacent converged points."""
    below, above = haze[:-1], haze[1:]
    crossings = np.flatnonzero((below > 0) & (below < HAZE_REFERENCE) & (above >= HAZE_REFERENCE))
    if not crossings.size:
        return None

    index = crossings[0]
    weight = np.log(HAZE_REFERENCE / below[index]) / np.log(above[index] / below[index])
    bounds = ratios[index:index + 2]
    ratio = np.exp(np.dot([1 - weight, weight], np.log(bounds)))
    fluxes = methane[index:index + 2]
    if (fluxes > 0).all():
        flux = np.exp(np.dot([1 - weight, weight], np.log(fluxes)))
    else:
        flux = np.dot([1 - weight, weight], fluxes)
    return ratio, flux, bounds


def plot_haze_methane(filename, output, show=False):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FixedLocator, FormatStrFormatter

    ratios, diagnostics, (irradiance, co2_pressure) = load_diagnostics(filename)
    series = [(*STARS[star], *values) for star, values in diagnostics.items()]
    if not any(np.isfinite(haze).any() for haze, *_ in diagnostics.values()):
        raise ValueError(f'No converged cases to plot in {filename}')

    with plt.style.context('default'):
        fig, (haze_ax, methane_ax, loss_ax) = plt.subplots(
            3, 1, figsize=(7, 9), sharex=True, layout='constrained'
        )
        fig.suptitle(
            f'Haze production and methane supply\n'
            f'{irradiance:g} S₀ · CO₂ partial pressure {co2_pressure:g} bar',
            fontsize=14,
        )
        haze_ax.set_yscale('log', nonpositive='mask')
        signed_flux = any(np.any(methane <= 0) for *_, methane, _, _ in series)
        if signed_flux:
            methane_ax.set_yscale('symlog', linthresh=METHANE_REFERENCE / 100)
        else:
            methane_ax.set_yscale('log')
        methane_ax.set_xscale('log')
        methane_ax.set_xlim(ratios[0] * 0.92, ratios[-1] * 1.08)
        methane_ax.xaxis.set_major_locator(FixedLocator([0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0]))
        methane_ax.xaxis.set_major_formatter(FormatStrFormatter('%g'))
        loss_ax.set_xlabel('Surface CH₄/CO₂ ratio')
        loss_ax.set_ylabel('Share of chemical C₂H loss (%)')
        loss_ax.set_yscale('log', nonpositive='mask')
        loss_ax.grid(axis='y', color='0.9')
        loss_ax.set_axisbelow(True)
        handles = [Line2D([0], [0], color='0.25', linestyle=style, label=label)
                   for label, style in C2H_CHANNELS.values()]
        loss_ax.legend(handles=handles, loc='lower center', bbox_to_anchor=(0.5, 1.02),
                       ncols=2, frameon=False, fontsize=9)
        haze_ax.set_ylabel('Column haze production\n(g cm⁻² s⁻¹)')
        methane_ax.set_ylabel('Surface CH₄ flux\n(molecules cm⁻² s⁻¹)')
        for ax, reference, label in (
            (haze_ax, HAZE_REFERENCE, 'Titan haze production (3 × 10⁻¹⁴)'),
            (methane_ax, METHANE_REFERENCE, 'Earth CH₄ flux (1.4 × 10¹¹)'),
        ):
            ax.grid(axis='y', color='0.9', linewidth=0.75)
            ax.set_axisbelow(True)
            ax.axhline(reference, color='0.4', linewidth=0.9, linestyle='--')
            ax.annotate(
                label, (0.02, reference), xycoords=ax.get_yaxis_transform(),
                xytext=(0, 5), textcoords='offset points', color='0.35', fontsize=8,
            )

        for label, color, marker, haze, methane, fractions, photolysis in series:
            style = {'color': color, 'marker': marker, 'markersize': 3.4,
                     'linewidth': 1.65}
            haze_ax.plot(ratios, haze, label=label, **style)
            methane_ax.plot(ratios, methane, **style)
            for index, (_, linestyle) in enumerate(C2H_CHANNELS.values()):
                loss_ax.plot(ratios, 100 * fractions[:, index], color=color, linestyle=linestyle)
            above = np.flatnonzero(haze >= HAZE_REFERENCE)
            if above.size:
                index = above[0]
                ch4, co2_h2o = photolysis[index]
                ratio = co2_h2o / ch4 if ch4 > 0 else np.nan
                print(f'{label} at first saved case above the benchmark (CH₄/CO₂={ratios[index]:.4f}): '
                      f'CH₄ photolysis {ch4:.3e}, CO₂ + H₂O photolysis {co2_h2o:.3e} '
                      f'molecules cm⁻² s⁻¹ (column rates); ratio {ratio:.3g}')
            crossing = first_haze_crossing(ratios, haze, methane)
            if crossing is None:
                print(f'{label} has no bracketed upward crossing.')
                continue
            ratio, flux, bounds = crossing
            print(f'{label} crosses at CH₄/CO₂ ≈ {ratio:.3f} '
                  f'({bounds[0]:.3f}–{bounds[1]:.3f}), CH₄ flux ≈ {flux:.2e} molecules cm⁻² s⁻¹')
            for ax, y in ((haze_ax, HAZE_REFERENCE), (methane_ax, flux)):
                ax.scatter(ratio, y, marker=marker, s=52, facecolor='white',
                           edgecolor=color, linewidth=1.5, zorder=5)
        haze_ax.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02),
                       frameon=False, ncols=3, fontsize=8)

        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=240)
        print(f'Saved {output}')
        if show:
            plt.show()
        plt.close(fig)


ARC_URL = (
    'https://raw.githubusercontent.com/ernewton/TSS_ARC/'
    'c3d64174fd5b4b686c11e570f6b926670e2c039d/'
    'TSS%20Activity%20and%20Rotation%20Catalog/TSS_ARC.csv'
)
ARC_SHA256 = '21d3bc3510b0937a719f9fe04e17ab58ac47db2e19351491ca6498886ed9e31f'
# Midpoints of adjacent dwarf subclasses in the Pecaut–Mamajek sequence.
DWARF_BOUNDARIES = (3890, 5325, 5990, 7310)
# Temperatures adopted in the MUSCLES workflow and Peacock et al. Table 1.
HWO_CANDIDATES = (
    ('MUSCLES', 'C2', (('WASP-17', 6548),)),
    ('Peacock', 'C3', (('HD 32147', 4726),)),
    ('Solar', '0.25', (('Sun', 5777),)),
)


def plot_hwo_targets(cache, output, show=False):
    import matplotlib.pyplot as plt

    if not cache.exists():
        cache.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(ARC_URL, timeout=60) as response:
            data = response.read()
        if sha256(data).hexdigest() != ARC_SHA256:
            raise ValueError('Downloaded HWO catalog checksum mismatch')
        with TemporaryDirectory(dir=cache.parent) as scratch:
            pending = Path(scratch) / cache.name
            pending.write_bytes(data)
            pending.replace(cache)
    if sha256(cache.read_bytes()).hexdigest() != ARC_SHA256:
        raise ValueError(f'HWO catalog checksum mismatch in {cache}')

    temperatures = {'1': [], '2': []}
    totals = dict.fromkeys(temperatures, 0)
    with cache.open(newline='', encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            tier = row['TSS_tier']
            if tier not in temperatures:
                continue
            totals[tier] += 1
            temperature = float(row['Teff'] or 'nan')
            if np.isfinite(temperature) and temperature > 0:
                temperatures[tier].append(temperature)
    for tier, values in temperatures.items():
        print(f'Tier {tier}: {len(values)} of {totals[tier]} targets have a temperature')

    values = np.concatenate(list(temperatures.values()))
    bins = np.arange(200 * np.floor(values.min() / 200), 200 * np.ceil(values.max() / 200) + 1, 200)
    with plt.style.context('default'):
        fig, (ax, candidates) = plt.subplots(
            2, 1, figsize=(8, 5.4), sharex=True, height_ratios=(4, 1), layout='constrained'
        )
        ax.hist(list(temperatures.values()), bins=bins, stacked=True, color=['C0', 'C1'],
                label=[f'Tier {tier} ({len(teff)})' for tier, teff in temperatures.items()])
        for boundary in DWARF_BOUNDARIES:
            ax.axvline(boundary, color='0.45', linestyle='--', linewidth=1)
        edges = (bins[0], *DWARF_BOUNDARIES, bins[-1])
        for label, lo, hi in zip(('M', 'K', 'G', 'F', 'Hotter'), edges[:-1], edges[1:], strict=True):
            ax.text((lo + hi) / 2, 1.02, label, transform=ax.get_xaxis_transform(), ha='center')
        ax.set(xlim=(bins[0], bins[-1]), ylabel='Number of stars')
        for y, (group, color, stars) in enumerate(reversed(HWO_CANDIDATES)):
            for name, temperature in stars:
                candidates.plot(temperature, y, marker='o', color=color)
                candidates.annotate(
                    name, (temperature, y), xytext=(6, 0),
                    textcoords='offset points', ha='left',
                    va='center', fontsize=8, color=color,
                )
        for boundary in DWARF_BOUNDARIES:
            candidates.axvline(boundary, color='0.7', linestyle='--', linewidth=0.75)
        candidates.set(ylim=(-0.5, 2.5), yticks=range(len(HWO_CANDIDATES)),
                       yticklabels=[group for group, _, _ in reversed(HWO_CANDIDATES)],
                       xlabel='Effective temperature (K)')
        fig.suptitle('HWO TSS25 targets · Tiers 1 and 2')
        ax.legend()
        output.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(output, dpi=240)
        if show:
            plt.show()
        plt.close(fig)
    print(f'Saved {output}')


def main():
    haze_output = ROOT / 'figures/haze_methane.png'
    targets_output = ROOT / 'figures/hwo_target_temperatures.png'
    targets_cache = ROOT / 'results/cache/tss_arc.csv'

    parser = argparse.ArgumentParser(
        description=__doc__, epilog='With no subcommand, generate all figures.'
    )
    plots = parser.add_subparsers(dest='plot')
    haze = plots.add_parser('haze-methane', help='Plot haze production and methane supply across the grid.')
    haze.add_argument('--grid', type=Path, default=GRID_FILE)
    haze.add_argument('--output', type=Path, default=haze_output)
    haze.add_argument('--show', action='store_true', help='Display the figure after saving it.')
    targets = plots.add_parser('hwo-targets', help='Plot effective temperatures of HWO Tier 1 and 2 stars.')
    targets.add_argument('--cache', type=Path, default=targets_cache)
    targets.add_argument('--output', type=Path, default=targets_output)
    targets.add_argument('--show', action='store_true')
    parser.set_defaults(show=False)
    args = parser.parse_args()
    if not args.show:
        import matplotlib

        matplotlib.use('Agg')
    if args.plot is None:
        plot_haze_methane(GRID_FILE, haze_output, args.show)
        plot_hwo_targets(targets_cache, targets_output, args.show)
    elif args.plot == 'hwo-targets':
        plot_hwo_targets(args.cache, args.output, args.show)
    else:
        plot_haze_methane(args.grid, args.output, args.show)


if __name__ == '__main__':
    main()
