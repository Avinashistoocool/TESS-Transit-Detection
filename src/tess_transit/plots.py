"""Headless diagnostic and recovery plots."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from .transit import phase


def recovery_map(summary, output, observable=False):
    if not summary:
        return
    radii = sorted({s['radius'] for s in summary})
    periods = sorted({s['period'] for s in summary})
    key = 'recovery_observable' if observable else 'recovery'
    lookup = {(s['radius'], s['period']): s for s in summary}
    matrix = np.full((len(radii), len(periods)), np.nan)
    for i, radius in enumerate(radii):
        for j, period in enumerate(periods):
            value = lookup[(radius, period)][key]
            matrix[i, j] = np.nan if value is None else value
    fig, ax = plt.subplots(figsize=(7, 4.5))
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad('#dddddd')
    image = ax.imshow(np.ma.masked_invalid(matrix), origin='lower', aspect='auto', vmin=0, vmax=1, cmap=cmap)
    ax.set_xticks(range(len(periods)), [f'{x:g}' for x in periods])
    ax.set_yticks(range(len(radii)), [f'{x:g}' for x in radii])
    ax.set(xlabel='Orbital period [days]', ylabel='Planet radius [Earth radii]', title='Recovery' + (' (observable trials)' if observable else ' (all injected trials)'))
    for i in range(len(radii)):
        for j in range(len(periods)):
            if np.isfinite(matrix[i,j]):
                ax.text(j, i, f'{matrix[i,j]:.0%}', ha='center', va='center', color='white' if matrix[i,j] < 0.55 else 'black')
    fig.colorbar(image, ax=ax, label='Recovered fraction')
    fig.tight_layout()
    fig.savefig(output, dpi=140)
    plt.close(fig)


def diagnostics_plot(curve, candidate, output):
    if candidate is None:
        return
    phase_time = phase(curve.time, candidate.period, candidate.epoch)
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(8, 7))
    ax.scatter(phase_time, curve.flux, s=5, alpha=0.3, color='steelblue', label='cadences')
    edges = np.linspace(-candidate.duration*2, candidate.duration*2, 41)
    centers = (edges[:-1]+edges[1:])/2
    medians = [np.median(curve.flux[(phase_time >= a) & (phase_time < b)]) if np.any((phase_time >= a) & (phase_time < b)) else np.nan for a,b in zip(edges[:-1],edges[1:])]
    ax.plot(centers, medians, color='black', lw=1, label='phase median')
    ax.axvspan(-candidate.duration/2, candidate.duration/2, color='orange', alpha=0.2)
    ax.set(xlim=(-candidate.duration*2, candidate.duration*2), xlabel='Time from transit [days]', ylabel='Normalized flux', title=f'P={candidate.period:.5f} d; SNR={candidate.snr:.1f}; transits={candidate.transit_count}')
    ax.legend()
    bx.scatter(curve.time, curve.flux, s=3, alpha=0.35, color='steelblue')
    for i in range(int(np.floor((curve.time[0]-candidate.epoch)/candidate.period)), int(np.ceil((curve.time[-1]-candidate.epoch)/candidate.period))+1):
        bx.axvline(candidate.epoch+i*candidate.period, color='orange', alpha=0.5, lw=0.7)
    bx.set(xlabel='Time [days]', ylabel='Normalized flux')
    fig.tight_layout()
    fig.savefig(output, dpi=140)
    plt.close(fig)
