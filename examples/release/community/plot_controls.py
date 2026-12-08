#!/usr/bin/env python3
"""Display saved numerical controls, without performing RT or instrument modeling."""
import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def load_rows(path):
    with Path(path).open() as stream:
        rows = [{key: float(value) for key, value in row.items()}
                for row in csv.DictReader(stream)]
    if len(rows) != 18 or any(not all(math.isfinite(x) for x in row.values())
                              or row['I'] <= 0 for row in rows):
        raise ValueError('Expected 18 finite positive-intensity control rows')
    expected = {(p, w) for p in (0, 30, 60, 90, 120, 150)
                for w in (1.25, 1.65, 2.2)}
    if {(r['phase_deg'], r['wavelength_um']) for r in rows} != expected:
        raise ValueError('Incomplete control coordinates')
    return rows


def draw(folder, output):
    folder, output = Path(folder), Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError('Preserve existing plot')
    if output.suffix.lower() != '.png':
        raise ValueError('Use PNG for these non-publication controls')
    if not (folder / 'COMPLETED.toml').is_file():
        raise ValueError('Controls have no completion record')
    lambert, rayleigh = (load_rows(folder / (name + '.csv'))
                         for name in ('lambert', 'rayleigh'))
    plt.rcParams.update({'font.size': 11, 'axes.labelsize': 12})
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.8))
    fig.subplots_adjust(left=.08, right=.98, bottom=.21, top=.75, wspace=.36)
    colors = ('#0072b2', '#d55e00', '#009e73')
    for wavelength, color in zip((1.25, 1.65, 2.2), colors):
        rows = sorted((r for r in rayleigh if r['wavelength_um'] == wavelength),
                      key=lambda r: r['phase_deg'])
        phases = [r['phase_deg'] for r in rows]
        values = ([r['I'] for r in rows], [r['Q'] for r in rows],
                  [100 * math.hypot(r['Q'], r['U']) / r['I'] for r in rows])
        for ax, data in zip(axes, values):
            ax.plot(phases, data, color=color, marker='o', ms=3.5, lw=1.6)
    rows = sorted((r for r in lambert if r['wavelength_um'] == 1.25),
                  key=lambda r: r['phase_deg'])
    for ax, data in zip(axes, ([r['I'] for r in rows], [0] * 6, [0] * 6)):
        ax.plot([r['phase_deg'] for r in rows], data, color='#333333', ls=':', lw=1.6)
        ax.set_xlim(0, 150)
        ax.set_xticks([0, 30, 60, 90, 120, 150])
        ax.ticklabel_format(axis='y', style='plain', useOffset=False)
        ax.grid(alpha=.2)
    for ax, label in zip(axes, (r'$I=A_g\Phi$', 'Signed Q (SWJ21 frame)', 'Planet-only DOLP [%]')):
        ax.set_ylabel(label)
    handles = [Line2D([], [], color=c, marker='o', ms=4,
                      label=r'Rayleigh %.2f $\mu$m' % w)
               for w, c in zip((1.25, 1.65, 2.2), colors)]
    handles.append(Line2D([], [], color='#333333', ls=':', label='Lambert sphere'))
    fig.suptitle('Ideal reflected-light numerical controls', x=.53, y=.99, fontsize=14)
    fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(.53, .92),
               ncol=4, frameon=False)
    fig.text(.53, .055, r'Phase angle, $\alpha$ [deg]', ha='center', fontsize=12)
    fig.savefig(str(output), dpi=180, facecolor='white')
    plt.close(fig)
    return 36


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    print('Plotted %d saved rows' % draw(args.input_dir, args.output))
