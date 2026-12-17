#!/usr/bin/env python3
"""Plot emitted nonlinear monitors; select only accepted ParaView pseudo-steps."""
import argparse
import csv
import json
import pathlib
import re
import xml.etree.ElementTree as ET

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import yaml

from analyze import field_values, neutron_balance


def write_csv(path, rows):
    if not rows:
        return
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=keys)
        writer.writeheader()
        writer.writerows(rows)


def process(directory):
    directory = pathlib.Path(directory).resolve()
    card = yaml.safe_load((directory / 'input.yaml').read_text())
    pseudo = card['solve']['mode'] == 'transient'
    log = (directory / 'run.log').read_text()
    # Explicit groups may still form an outer Picard cycle. Classify the
    # emitted outer monitor, not the mere presence of group configuration.
    newton = not re.search(r'^(steady|Transient) Picard block ', log, re.M)
    pvd = directory / 'run/core/core.pvd'
    frames = []
    if pvd.is_file():
        for frame in ET.parse(pvd).getroot().iter('DataSet'):
            cycle = re.search(r'Cycle(\d+)', frame.attrib['file'])
            if cycle is None:
                raise ValueError('ParaView frame does not identify its accepted cycle')
            frames.append(dict(step=int(cycle[1]), pseudo_time=float(frame.attrib['timestep']),
                               file=frame.attrib['file']))
    selected = {f['step']: f['pseudo_time'] for f in frames}
    if pseudo and not frames:
        raise ValueError('Pseudo-time report requires the accepted-frame PVD index')

    iterations, steps, pending = [], [], []
    tau = card.get('time', {}).get('initial', 0.)
    for line in log.splitlines():
        nm = re.search(r'Newton (\S+) call (\d+) iteration (\d+): (.*)', line)
        pm = re.search(r'(steady|Transient) Picard block (\d+) iteration (\d+): (.*)', line)
        sm = re.search(r'Pseudo-steady step (\d+): (.*)', line)
        if nm and newton and nm[1] == card['solve']['groups'][0]['name']:
            values = dict(re.findall(r'([\w_]+)=([^, ]+)', nm[4]))
            row = dict(algorithm='Newton', solve_call=int(nm[2]), iteration=int(nm[3]),
                       scaled_residual_l2=float(values['scaled_residual']),
                       initial_residual_l2=float(values['initial_residual']),
                       normalized_residual_l2=float(values['normalized_residual_l2']),
                       tolerance=float(values['tolerance']), converged=int(values['converged']))
            if pseudo:
                pending.append(row)
            else:
                iterations.append(dict(step=0, **row))
        elif pm and not newton:
            values = dict(re.findall(r'([\w_-]+)=([^, ]+)', pm[4]))
            if 'normalized_residual_l2' not in values:
                raise ValueError('Full normalized Picard L2 monitor was not enabled')
            row = dict(algorithm='Picard', block=int(pm[2]), iteration=int(pm[3]),
                       scaled_residual_l2=float(values['scaled_residual_l2']),
                       initial_residual_l2=float(values['initial_residual_l2']),
                       normalized_residual_l2=float(values['normalized_residual_l2']),
                       tolerance=float(values['tolerance']), update=float(values['update']),
                       fixed_point_defect=float(values.get('defect', 'nan')))
            # Direct steady log uses the descriptive label "fixed-point defect".
            if 'fixed-point defect=' in pm[4]:
                row['fixed_point_defect'] = float(re.search(r'fixed-point defect=([^, ]+)', pm[4])[1])
            row['step'] = int(values['step']) if pseudo else 0
            row['attempt'] = int(values['attempt']) if pseudo else 1
            if pseudo:
                pending.append(row)
            else:
                iterations.append(row)
        elif sm:
            values = dict(re.findall(r'([\w_]+)=([^, ]+)', sm[2]))
            step = int(sm[1])
            tau += float(values['dt'])
            steps.append(dict(step=step, pseudo_time=tau, **{k: float(v) for k, v in values.items()},
                              selected=int(step in selected)))
            if pending:
                # A successful step may follow rejected attempts. Keep only the
                # final nonlinear solve in its sampled curve; raw logs retain all.
                key = 'solve_call' if newton else 'attempt'
                last = pending[-1][key]
                for row in pending:
                    if row[key] == last and step in selected:
                        iterations.append(dict(row, step=step, pseudo_time=selected[step]))
                pending = []
    if not iterations:
        raise ValueError('No accepted nonlinear convergence data found')
    write_csv(directory / 'convergence.csv', iterations)
    write_csv(directory / 'pseudo-steady.csv', steps)
    (directory / 'process-index.json').write_text(json.dumps(dict(
        pseudo_time=pseudo, frames=frames, plotted_steps=sorted({r['step'] for r in iterations}),
        rows=len(iterations), raw_log='run.log', norm='global free algebraic L2 with fixed equation scales / initial norm of this solve',
        zero_initial_denominator=1.,
        stopping='Newton: max(atol, rtol*R0); Picard: update, unrelaxed defect and refreshed full residual; pseudo: R_st, accepted update and no-accumulation balance'), indent=2))

    fig, ax = plt.subplots(figsize=(8.5, 5), layout='constrained')
    for step in sorted({row['step'] for row in iterations}):
        rows = [r for r in iterations if r['step'] == step]
        label = (f'accepted step {step}, pseudo-time {selected[step]:g}' if pseudo else rows[0]['algorithm'])
        y = [max(r['normalized_residual_l2'], np.finfo(float).tiny) for r in rows]
        if newton and len(rows) == 1 and rows[0]['converged']:
            label += ' (initial already below tolerance)'
        curve, = ax.semilogy([r['iteration'] for r in rows], y, marker='.' if newton else None, label=label)
        if newton:
            denominator = rows[0]['initial_residual_l2'] or 1.
            ax.axhline(rows[0]['tolerance']/denominator, color=curve.get_color(), ls=':', lw=1)
    ax.set(xlabel='Nonlinear iteration (0 = initial)', ylabel='Normalized scaled residual, global L2',
           title=('Pseudo-steady ' if pseudo else 'Steady ') + ('Newton' if newton else 'Picard'))
    ax.grid(True, which='both', alpha=.25)
    ax.legend(fontsize=8)
    if newton:
        fig.supxlabel('Dotted lines: actual stopping limits / initial residual; absolute tolerance remains active.', fontsize=9)
    fig.savefig(directory / 'convergence.png', dpi=180)
    plt.close(fig)
    if steps:
        fig, ax = plt.subplots(figsize=(8.5, 5), layout='constrained')
        criteria = card['time']['pseudo_steady']
        for key, tol in [('R_st', 'residual_tolerance'), ('update', 'update_tolerance'),
                         ('no_accumulation_balance', 'balance_tolerance')]:
            ax.semilogy([r['step'] for r in steps], [max(r[key]/criteria[tol], 1e-20) for r in steps], '.-', label=key + ' / tolerance')
        ax.axhline(1., color='black', ls='--', lw=1)
        ax.set(xlabel='Accepted pseudo-step', ylabel='Steady stopping measures / tolerances',
               title='All three measures must reach 1 or below')
        ax.grid(True, which='both', alpha=.25)
        ax.legend()
        fig.savefig(directory / 'pseudo-steady.png', dpi=180)
        plt.close(fig)


def plot_fields(directory):
    directory = pathlib.Path(directory)
    fig, axes = plt.subplots(2, 3, figsize=(12, 10), layout='constrained')
    settings = [('phi', 1e18, 0., 'Neutron flux / 1e18 (m^-2 s^-1)', 'viridis'),
                ('C', 1e18, 0., 'Precursor C / 1e18 (m^-3)', 'viridis'),
                ('Ts', 1., 273.15, 'Solid temperature (C)', 'inferno'),
                ('Tf', 1., 273.15, 'Fluid temperature (C)', 'inferno'),
                ('p', 1e6, 0., 'Pressure (MPa)', 'cividis'),
                ('u', 1., 0., 'Phase axial speed (m/s)', 'viridis')]
    for ax, (field, scale, offset, title, cmap) in zip(axes.flat, settings):
        values, _ = field_values(directory / 'run', field)
        xs = sorted({x for x, z in values})
        zs = sorted({z for x, z in values})
        data = (np.array([[values[x, z] for x in xs] for z in zs])-offset)/scale
        artist = ax.pcolormesh(xs, zs, data, shading='auto', cmap=cmap, rasterized=True)
        ax.set(xlabel='x (m)', ylabel='z (m)', title=title, xlim=(0, 2), ylim=(0, 3), aspect='equal')
        fig.colorbar(artist, ax=ax, shrink=.87)
    fig.suptitle('Homogenized rod-lattice mathematical model | Natural steady branch | Unit thickness 1 m')
    fig.savefig(directory / 'fields.png', dpi=180)
    plt.close(fig)
    report, rows = neutron_balance(directory / 'run')
    (directory / 'neutron-boundary.json').write_text(json.dumps(report, indent=2))
    write_csv(directory / 'neutron-boundary.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('directory')
    parser.add_argument('--fields', action='store_true')
    args = parser.parse_args()
    process(args.directory)
    if args.fields:
        plot_fields(args.directory)
