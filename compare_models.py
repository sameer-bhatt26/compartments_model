"""Fit release data through day 7 and compare predictions through day 21.

Run --help for CSV/XLSX inputs. --demo is explicitly synthetic, not paper data.
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import norm

from internal.fitting import compare_models, observations
from internal.reversible_binding import simulate_release


def predictor(config, release_unit):
    model = dict(config['model'])
    if not 0 < model.get('bound_fraction', .1388) < 1:
        raise ValueError('Comparing binding rates requires an initially bound fraction strictly between 0 and 1.')
    count = int(config.get('count', 1))
    sd, bins = float(config.get('size_sd', 0)), int(config.get('size_bins', 10))
    if count < 1 or sd < 0 or not np.isfinite(sd) or bins < 1:
        raise ValueError('Invalid object count or size-distribution settings.')
    radii, weights = np.array([model['radius']]), np.array([count])
    if model['geometry'] == 'slab':
        if sd or count != 1:
            raise ValueError('Slabs require count=1 and no radius distribution.')
    if sd:
        sizes = norm.ppf((np.arange(count) + .5) / count, loc=model['radius'], scale=sd)
        if np.any(sizes <= 0):
            raise ValueError('The size distribution contains nonpositive radii.')
        if np.ptp(sizes) == 0:
            radii, weights = sizes[:1], np.array([count])
        else:
            weights, edges = np.histogram(sizes, bins=bins)
            radii = (edges[1:] + edges[:-1]) / 2
            occupied = weights > 0
            radii, weights = radii[occupied], weights[occupied]
    initial_mass = model['total_mass'] * count
    factor = {'mass': 1., 'fraction': 1 / initial_mass, 'percent': 100 / initial_mass}[release_unit]

    def predict(time, D, v, k_off):
        unique, inverse = np.unique(np.asarray(time, float), return_inverse=True)
        result = np.zeros(len(unique))
        for radius, weight in zip(radii, weights):
            params = dict(model, radius=float(radius), diffusion=D, erosion=v, k_off=k_off)
            result += weight * simulate_release(unique, **params)['released_mass']
        return factor * result[inverse]

    return predict


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data', type=Path, help='CSV or XLSX with time, release and optional sigma columns')
    parser.add_argument('--config', type=Path, help='JSON containing model geometry, units and initial_guess [D,v,k_off]')
    parser.add_argument('--release-unit', choices=['percent', 'fraction', 'mass'], default='percent')
    parser.add_argument('--fit-through', type=float, default=7., help='Fit cutoff in the data time unit')
    parser.add_argument('--predict-through', type=float, default=21., help='Prediction endpoint in the same unit')
    parser.add_argument('--profile-points', type=int, default=9)
    parser.add_argument('--profile-min', type=float, help='Smallest positive rate (inverse data time unit)')
    parser.add_argument('--profile-max', type=float, help='Largest rate (inverse data time unit)')
    parser.add_argument('--max-nfev', type=int, default=200)
    parser.add_argument('--out', type=Path, default=Path('results/comparison'))
    parser.add_argument('--demo', action='store_true', help='Use clearly labeled synthetic measurements')
    args = parser.parse_args()
    if args.fit_through <= 0 or args.predict_through < args.fit_through or args.profile_points < 2:
        parser.error('Use 0 < fit-through <= predict-through and at least two profile points.')
    if args.demo:
        if args.data or args.config:
            parser.error('--demo cannot be combined with --data or --config.')
        config = dict(model=dict(geometry='cylinder', radius=1., height=10., compartments=6,
                                total_mass=120., bound_fraction=.1388),
                      initial_guess=[.08, .002, .1],
                      units=dict(time='day', length='arbitrary length unit', mass='arbitrary mass unit'),
                      synthetic=True,
                      data_description='SYNTHETIC DEMONSTRATION - not experimental betamethasone data')
        args.release_unit = 'percent'
        predict = predictor(config, args.release_unit)
        time = np.r_[0., np.geomspace(.02, args.fit_through, 17)]
        sigma = np.full(len(time), .35)
        values = predict(time, .1, .003, .15) + np.random.default_rng(560).normal(0, sigma)
        frame = pd.DataFrame(dict(time=time, release=values, sigma=sigma))
    else:
        if args.data is None or args.config is None:
            parser.error('Supply --data and --config, or use --demo.')
        config = json.loads(args.config.read_text(encoding='utf-8'))
        frame = pd.read_excel(args.data) if args.data.suffix.lower() == '.xlsx' else pd.read_csv(args.data)
        if not {'time', 'release'}.issubset(frame.columns):
            raise ValueError('Input requires named time and release columns; sigma is optional.')
        predict = predictor(config, args.release_unit)
    time, values, sigma = observations(frame['time'], frame['release'], frame.get('sigma'))
    selected = time <= args.fit_through
    if selected.sum() < 4:
        raise ValueError('At least four observations must be inside the fitting window.')
    profile_min = args.profile_min if args.profile_min is not None else .001 / args.fit_through
    profile_max = args.profile_max if args.profile_max is not None else 100 / args.fit_through
    if not 0 < profile_min < profile_max or not np.isfinite(profile_max):
        raise ValueError('Use finite 0 < profile-min < profile-max.')
    rates = np.geomspace(profile_min, profile_max, args.profile_points)
    result = compare_models(predict, time[selected], values[selected], config['initial_guess'],
                            radius=config['model']['radius'],
                            sigma=None if sigma is None else sigma[selected],
                            profile_rates=rates, upper=config.get('upper_bounds'),
                            max_nfev=args.max_nfev, progress=lambda text: print(text, flush=True))
    grid = np.linspace(0, args.predict_through, 301)
    curves = {'time': grid}
    for name in ['irreversible', 'reversible']:
        fit = result[name]
        curves[name] = predict(grid, fit['D'], fit['v'], fit['k_off'])
    curves['difference'] = curves['reversible'] - curves['irreversible']
    for index, fit in enumerate(result['profile']):
        if fit['success']:
            curves['profile_' + str(index)] = predict(grid, fit['D'], fit['v'], fit['k_off'])
    result.update(config=config, release_unit=args.release_unit, fit_through=args.fit_through,
                  predict_through=args.predict_through, synthetic=bool(args.demo or config.get('synthetic', False)),
                  source_data=None if args.demo else str(args.data.resolve()))
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / 'fit_summary.json').write_text(json.dumps(result, indent=2, allow_nan=False), encoding='utf-8')
    pd.DataFrame(curves).to_csv(args.out / 'predictions.csv', index=False)
    pd.DataFrame(result['profile']).drop(columns=['prediction', 'residuals']).to_csv(args.out / 'rate_profile.csv', index=False)
    observation_table = pd.DataFrame(dict(time=time, release=values, used_for_fit=selected))
    if sigma is not None:
        observation_table['sigma'] = sigma
    for name in ['irreversible', 'reversible']:
        fit = result[name]
        observation_table[name] = predict(time, fit['D'], fit['v'], fit['k_off'])
        observation_table[name + '_residual'] = observation_table[name] - values
    observation_table.to_csv(args.out / 'observations_and_residuals.csv', index=False)
    (args.out / 'model_config.json').write_text(json.dumps(config, indent=2), encoding='utf-8')
    if args.demo:
        frame.to_csv(args.out / 'synthetic_measurements.csv', index=False)

    units = config.get('units', {})
    time_label = 'Time (' + units.get('time', 'input time unit') + ')'
    release_label = 'Released (' + (units.get('mass', 'mass unit') if args.release_unit == 'mass'
                                  else {'percent': '%', 'fraction': 'fraction'}[args.release_unit]) + ')'
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    for ax in axes[0]:
        ax.errorbar(time[selected], values[selected], yerr=None if sigma is None else sigma[selected],
                    fmt='o', ms=4, color='black', label='Fitted observations')
        if np.any(~selected):
            ax.plot(time[~selected], values[~selected], 'x', color='gray', label='Held-out observations')
        ax.plot(grid, curves['irreversible'], label='Irreversible', color='#44546a')
        ax.plot(grid, curves['reversible'], label='Reversible', color='#c91535')
        ax.axvline(args.fit_through, color='gray', linestyle=':', linewidth=1)
        ax.set(xlabel=time_label, ylabel=release_label)
        ax.legend(fontsize=8)
    axes[0, 0].set(title='Fit window', xlim=(0, args.fit_through))
    axes[0, 1].set(title='Extrapolation and fixed-rate profile curves', xlim=(0, args.predict_through))
    for key, curve in curves.items():
        if key.startswith('profile_'):
            axes[0, 1].plot(grid, curve, color='#c91535', alpha=.12, linewidth=.8)
    axes[1, 0].plot(grid, curves['difference'], color='#c91535')
    axes[1, 0].axhline(0, color='gray', linewidth=.7)
    axes[1, 0].axvline(args.fit_through, color='gray', linestyle=':')
    axes[1, 0].set(title='Reversible minus irreversible', xlabel=time_label,
                   ylabel='Difference (' + ('percentage points' if args.release_unit == 'percent' else args.release_unit) + ')')
    profile = [row for row in result['profile'] if row['success']]
    axes[1, 1].plot([row['k_off'] for row in profile], [row['delta_objective'] for row in profile], 'o-')
    axes[1, 1].set_xscale('symlog', linthresh=profile_min / 2)
    ticks = np.r_[0., np.geomspace(profile_min, profile_max, 4)]
    axes[1, 1].set_xticks(ticks)
    axes[1, 1].set_xticklabels(['0'] + ['{:.2g}'.format(value) for value in ticks[1:]])
    axes[1, 1].set(title='Rate profile (not a confidence interval)',
                   xlabel='k_off (1/' + units.get('time', 'time unit') + ')',
                   ylabel='Increase in ' + ('weighted SSE' if sigma is not None else 'SSE'))
    for ax in axes.flat:
        ax.grid(alpha=.2)
    fig.suptitle(config.get('data_description', 'User-supplied release data; provenance not verified'), fontsize=11)
    fig.savefig(args.out / 'comparison.png', dpi=180)
    fig.savefig(args.out / 'comparison.pdf')
    plt.close(fig)
    print('Saved comparison to ' + str(args.out.resolve()), flush=True)
    print('Profile curves are sensitivity analyses, not confidence bands.', flush=True)
    for warning in result['warnings']:
        print('Fit warning: ' + warning, flush=True)


if __name__ == '__main__':
    main()
