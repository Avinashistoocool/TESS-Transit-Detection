"""Detection, deterministic injection–recovery and null controls."""
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
import numpy as np
from .data import Curve, concatenate, flatten, robust_sigma
from .metrics import finite, null_summary, summarize, write_csv, write_json
from .plots import diagnostics_plot, recovery_map
from .search import matches, period_grid, search
from .transit import Planet, event_indices, geometric_probability, inject


@dataclass
class Config:
    seed: int = 2026
    min_period: float = 1.0
    max_period: float = 12.0
    durations: list = field(default_factory=lambda: [0.05, 0.08, 0.12, 0.18, 0.25])
    frequency_step: float = 0.0
    max_periods: int = 3000
    bins: int = 2000
    min_transits: int = 2
    min_observed: int = 2
    min_event_points: int = 2
    snr: float = 7.0
    odd_even_max: float | None = None
    period_tolerance: float = 0.01
    epoch_tolerance: float = 0.02
    flatten_window: float = 1.0
    sigma_clip: float = 4.0
    iterations: int = 2
    gap_factor: float = 5.0
    max_stitch_gap: float = 30.0
    radii: list = field(default_factory=lambda: [1.0, 2.0, 4.0])
    periods: list = field(default_factory=lambda: [2.0, 5.0, 9.0])
    trials: int = 6
    null_trials: int = 12
    impact_max: float = 0.95
    star_radius: float = 1.0
    star_mass: float = 1.0
    duration: float = 0.12
    shape: str = 'trapezoid'
    exposure: float | None = None
    integration_samples: int = 7
    confidence: float = 0.95
    synthetic_days: float = 27.0
    synthetic_cadence: float = 1/720
    synthetic_noise: float = 0.0004

    def validate(self):
        if not 0 < self.min_period < self.max_period or self.max_periods < 2 or self.bins < 10:
            raise ValueError('invalid period grid or bins')
        if not self.durations or any(not np.isfinite(x) or x <= 0 for x in self.durations):
            raise ValueError('durations must be positive')
        if not self.radii or any(not np.isfinite(x) or x <= 0 for x in self.radii):
            raise ValueError('radii must be positive')
        if not self.periods or any(not np.isfinite(x) or x <= 0 for x in self.periods):
            raise ValueError('periods must be positive')
        if any(not self.min_period <= p <= self.max_period for p in self.periods):
            raise ValueError('injected periods must be inside search period range')
        if self.min_transits < 1 or self.min_observed < 1 or self.min_event_points < 1 or self.trials < 1 or self.null_trials < 0:
            raise ValueError('invalid trial or event minimum')
        if not 0 <= self.impact_max < 1 or self.star_radius <= 0 or self.star_mass <= 0 or self.duration <= 0:
            raise ValueError('invalid impact, stellar properties or duration')
        if self.duration >= min(self.periods) or self.duration >= self.min_period:
            raise ValueError('duration must be smaller than each injected and searched period')
        if self.snr <= 0 or not 0 < self.confidence < 1 or self.integration_samples < 1 or self.integration_samples % 2 == 0:
            raise ValueError('invalid SNR, confidence or exposure integration samples')
        if self.exposure is not None and self.exposure <= 0:
            raise ValueError('exposure must be positive')
        if self.odd_even_max is not None and self.odd_even_max <= 0:
            raise ValueError('odd_even_max must be positive')
        if self.shape not in ('box', 'trapezoid'):
            raise ValueError('invalid shape')
        if self.flatten_window <= 0 or self.sigma_clip <= 0 or self.iterations < 0 or self.gap_factor < 1 or self.max_stitch_gap <= 0:
            raise ValueError('invalid flattening or gap parameters')
        if not 0 <= self.period_tolerance < 1 or not 0 <= self.epoch_tolerance < 0.5:
            raise ValueError('invalid matching tolerances')
        if self.synthetic_days <= 0 or self.synthetic_cadence <= 0 or self.synthetic_noise <= 0:
            raise ValueError('invalid synthetic parameters')


def synthetic(config):
    rng = np.random.default_rng(config.seed)
    time = np.arange(0, config.synthetic_days, config.synthetic_cadence)
    trend = 1 + 0.002*np.sin(2*np.pi*time/7.3) + 0.001*np.cos(2*np.pi*time/12.8)
    flux = trend + rng.normal(0, config.synthetic_noise, len(time))
    error = np.full(len(time), config.synthetic_noise)
    # A downlink-like gap; this is not bridged by flattening.
    valid = ~((time > config.synthetic_days*0.48) & (time < config.synthetic_days*0.50))
    return Curve(time[valid], flux[valid], error[valid], 'synthetic', config.synthetic_cadence)


def groups(curves, stitch, config):
    if not curves:
        raise ValueError('no light curves')
    if not stitch:
        return [[c] for c in curves]
    ordered = sorted(curves, key=lambda c: c.time[0] if len(c.time) else np.inf)
    if len(ordered) < 2:
        return [ordered]
    result = []
    current = [ordered[0]]
    for previous, current_curve in zip(ordered, ordered[1:]):
        if not len(previous.time) or not len(current_curve.time):
            continue
        gap = current_curve.time[0] - previous.time[-1]
        # Adjacent sectors must share a cadence; overlap is allowed only when cadence agrees.
        compatible = abs(previous.dt-current_curve.dt) <= 0.1*max(previous.dt, current_curve.dt)
        if gap > config.max_stitch_gap or not compatible:
            result.append(current)
            current = []
        current.append(current_curve)
    if current:
        result.append(current)
    return result


def preprocess(curve, config):
    return flatten(curve, config.flatten_window, config.sigma_clip, config.iterations, config.gap_factor)


def detect(curve, config):
    periods = period_grid(config.min_period, config.max_period, float(curve.time[-1]-curve.time[0]), config.frequency_step, config.max_periods) if len(curve.time) else []
    flat = preprocess(curve, config)
    if not len(flat.time):
        return None, flat
    return search(flat, periods, config.durations, config.bins, config.min_transits), flat


def accepted(candidate, config):
    return bool(candidate is not None and candidate.depth > 0 and candidate.snr >= config.snr and candidate.transit_count >= config.min_transits and (config.odd_even_max is None or np.isfinite(candidate.odd_even_sigma) and candidate.odd_even_sigma <= config.odd_even_max))


def _record(candidate, config, kind, trial, radius=None, period=None, epoch=None, impact=None, observed=0, observable=False, geometric=None):
    row = {'kind': kind, 'trial': trial, 'radius': radius, 'period': period, 'epoch': epoch, 'impact': impact, 'observed_transits': observed, 'observable': observable, 'geometric_probability': geometric, 'accepted': accepted(candidate, config), 'recovered': False, 'false_positive': False, 'detected_period': None, 'detected_epoch': None, 'detected_duration': None, 'depth': None, 'snr': None, 'transit_count': None, 'odd_depth': None, 'even_depth': None, 'odd_even_sigma': None, 'in_points': None, 'noise': None, 'odd_count': None, 'even_count': None, 'duty_cycle': None, 'power': None}
    if candidate:
        for key, value in candidate.as_dict().items():
            row['detected_'+key if key in ('period','epoch','duration') else key] = value
    return row


def run(curves, config, stitch=False, output=None, plots=True):
    config.validate()
    groups_ = groups(curves, stitch, config)
    if len(groups_) != 1:
        raise ValueError('injection requires exactly one group; select one sector or use --stitch with a justified max gap')
    group = groups_[0]
    curve = concatenate(group)
    if len(curve.time) < 10:
        raise ValueError('not enough data for injection')
    # Duplicate timestamps in overlapping sectors are treated as one cadence; keep the smaller error.
    unique = np.unique(curve.time, return_index=True)[1]
    if len(unique) < len(curve.time):
        order = np.lexsort((curve.error, curve.time))
        x = curve.mask(order)
        keep = np.r_[True, np.diff(x.time) > 0]
        curve = x.mask(keep)
    else:
        curve = curve.mask(unique)
    rng = np.random.default_rng(config.seed)
    trials, nulls = [], []
    for radius in config.radii:
        for period in config.periods:
            for trial in range(config.trials):
                epoch = float(curve.time[0] + rng.uniform(0, period))
                impact = float(rng.uniform(0, config.impact_max))
                planet = Planet(period, epoch, config.duration, radius, impact, config.shape)
                events, _ = event_indices(curve.time, period, epoch, config.duration, curve.dt, config.min_event_points)
                observable = len(events) >= config.min_observed
                modified = replace(curve, flux=inject(curve, planet, config.star_radius, config.exposure, config.integration_samples))
                candidate, _ = detect(modified, config)
                row = _record(candidate, config, 'injection', trial, radius, period, epoch, impact, len(events), observable, geometric_probability(period, config.star_radius, config.star_mass, radius))
                row['recovered'] = bool(accepted(candidate, config) and matches(candidate, planet, config.period_tolerance, config.epoch_tolerance))
                trials.append(row)
    flat = preprocess(curve, config)
    trend = curve.flux / flat.flux
    residual = curve.flux - trend
    for trial in range(config.null_trials):
        # Shuffle empirical residuals without increasing the original measurement variance.
        residual = rng.permutation(residual)
        modified = replace(curve, flux=trend + residual)
        candidate, _ = detect(modified, config)
        row = _record(candidate, config, 'null', trial)
        row['false_positive'] = row['accepted']
        nulls.append(row)
    summary = summarize(trials, config.confidence)
    null = null_summary(nulls, config.confidence)
    report = {'config': asdict(config), 'stitch': stitch, 'n_points': len(curve.time), 'baseline_days': float(curve.time[-1]-curve.time[0]), 'grid': summary, 'null': null, 'trials': trials, 'null_trials': nulls}
    if output:
        directory = Path(output)
        directory.mkdir(parents=True, exist_ok=True)
        write_csv(directory/'trials.csv', trials)
        write_csv(directory/'null.csv', nulls)
        write_csv(directory/'recovery.csv', summary)
        write_json(directory/'report.json', finite(report))
        if plots:
            recovery_map(summary, directory/'recovery.png')
            recovery_map(summary, directory/'recovery_observable.png', observable=True)
        example = next((r for r in reversed(trials) if r['recovered']), None)
        if example:
            planet = Planet(example['period'], example['epoch'], config.duration, example['radius'], example['impact'], config.shape)
            modified = replace(curve, flux=inject(curve, planet, config.star_radius, config.exposure, config.integration_samples))
            candidate, flat = detect(modified, config)
            if plots:
                diagnostics_plot(flat, candidate, directory/'example_phase.png')
    return report


def detect_output(curves, config, stitch=False, output=None, known=None):
    config.validate()
    found = []
    for index, group in enumerate(groups(curves, stitch, config)):
        curve = concatenate(group)
        candidate, flat = detect(curve, config)
        row = {'group': index, 'sectors': [c.sector for c in group], 'n_points': len(curve.time), 'accepted': accepted(candidate, config), 'candidate': candidate.as_dict() if candidate else None}
        if known:
            planet = Planet(float(known['period']), float(known['epoch']), float(known.get('duration', config.duration)), float(known.get('radius', 1)), 0, config.shape)
            row['known_comparison'] = {'matches': matches(candidate, planet, config.period_tolerance, config.epoch_tolerance), 'known': known}
        found.append(row)
        if output:
            path = Path(output)
            path.mkdir(parents=True, exist_ok=True)
            diagnostics_plot(flat, candidate, path/f'group_{index}_phase.png')
    if output:
        write_json(Path(output)/'detection.json', finite({'config': asdict(config), 'groups': found}))
    return found
