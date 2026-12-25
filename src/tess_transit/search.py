"""Box least-squares period search and transit diagnostics."""
from dataclasses import dataclass
import numpy as np
from .data import robust_sigma
from .transit import phase, event_indices


@dataclass
class Candidate:
    period: float
    epoch: float
    duration: float
    depth: float
    snr: float
    power: float
    transit_count: int
    odd_depth: float
    even_depth: float
    odd_even_sigma: float
    in_points: int
    noise: float
    odd_count: int
    even_count: int
    duty_cycle: float

    def as_dict(self):
        return dict(vars(self))


def period_grid(min_period, max_period, baseline, frequency_step=0.0, max_periods=5000):
    if not (0 < min_period < max_period) or baseline <= 0 or max_periods < 2:
        raise ValueError("require 0 < min_period < max_period, baseline > 0 and max_periods >= 2")
    if frequency_step < 0:
        raise ValueError("frequency_step must be nonnegative")
    if frequency_step == 0:
        step = min(0.01, 0.05 / max(baseline, 1))
    else:
        step = frequency_step
    frequencies = np.arange(1/max_period, 1/min_period + step * 0.5, step)
    if len(frequencies) > max_periods:
        frequencies = np.linspace(1/max_period, 1/min_period, max_periods)
    if len(frequencies) < 2:
        frequencies = np.linspace(1/max_period, 1/min_period, 2)
    # Integer-period anchors supplement frequency sampling, independently of any injection grid.
    integers = np.arange(np.ceil(min_period), np.floor(max_period)+1)
    if len(integers):
        integers = integers[::max(1, int(np.ceil(len(integers)/max(1, max_periods//4))))]
        frequencies = np.unique(np.r_[frequencies, 1/integers])
    return np.sort(1/frequencies)


def _bls_period(time, y, weight, period, durations, bins):
    phase_values = np.remainder(time - time[0], period) / period
    # The bin at 0 is duplicated to make circular intervals simple; prefix sums are O(nbins).
    bin_index = np.minimum((phase_values * bins).astype(int), bins - 1)
    w = np.bincount(bin_index, weights=weight, minlength=bins)
    v = np.bincount(bin_index, weights=weight*y, minlength=bins)
    if not np.any(w):
        return None
    w2 = np.tile(w, 2)
    v2 = np.tile(v, 2)
    wp = np.r_[0.0, np.cumsum(w2)]
    vp = np.r_[0.0, np.cumsum(v2)]
    total_w, total_v = wp[bins], vp[bins]
    starts = np.arange(bins)
    best = None
    for duration in durations:
        width = max(1, int(round(duration / period * bins)))
        if width >= bins // 2:
            continue
        wi = wp[starts + width] - wp[starts]
        vi = vp[starts + width] - vp[starts]
        wo = total_w - wi
        if not np.any(wi > 0) or not np.any(wo > 0):
            continue
        depth = np.divide(total_v - vi, wo, out=np.zeros_like(wo), where=wo > 0) - np.divide(vi, wi, out=np.zeros_like(wi), where=wi > 0)
        power = np.divide(depth**2 * wi * wo, total_w, out=np.zeros_like(wi), where=(wi > 0) & (wo > 0) & (depth > 0))
        index = int(np.argmax(power))
        if not np.isfinite(power[index]) or power[index] <= 0:
            continue
        if best is None or power[index] > best[0]:
            best = (float(power[index]), index, width, float(depth[index]), duration)
    if best is None:
        return None
    power, index, width, depth, duration = best
    return power, (index + width / 2) / bins * period, duration, depth


def diagnostics(time, flux, error, period, epoch, duration, cadence, power):
    offsets = phase(time, period, epoch)
    inside = np.abs(offsets) <= duration / 2
    n = int(np.sum(inside))
    if n == 0 or np.sum(~inside) == 0:
        return None
    out = flux[~inside]
    noise = robust_sigma(out)
    if not np.isfinite(noise) or noise <= 0:
        noise = float(np.median(error[~inside]))
    if not np.isfinite(noise) or noise <= 0:
        return None
    # Event parity is relative to the first detected epoch; absolute epoch choice is irrelevant to consistency.
    index = np.floor((time - epoch) / period + 0.5).astype(int)
    odd = inside & (index % 2 != 0)
    even = inside & (index % 2 == 0)
    def depth(mask):
        return float(np.mean(out) - np.mean(flux[mask])) if np.any(mask) else float("nan")
    odd_depth, even_depth = depth(odd), depth(even)
    odd_n, even_n = int(np.sum(odd)), int(np.sum(even))
    odd_even = float(abs(odd_depth-even_depth) / (noise*np.sqrt(1/odd_n + 1/even_n))) if odd_n and even_n else float("nan")
    events, _ = event_indices(time, period, epoch, duration, cadence, min_points=1)
    return Candidate(float(period), float(epoch), float(duration), float(depth(inside)), float(depth(inside)*np.sqrt(n)*np.sqrt(len(out)/(n+len(out)))/noise), float(power), len(events), odd_depth, even_depth, odd_even, n, noise, len([i for i in events if i % 2]), len([i for i in events if i % 2 == 0]), float(duration/period))


def search(curve, periods, durations, bins=2000, min_transits=2):
    if len(curve.time) < 10 or len(periods) == 0 or len(durations) == 0:
        return None
    if bins < 10 or min_transits < 1:
        raise ValueError("bins >= 10 and min_transits >= 1")
    if np.any(np.asarray(durations) <= 0) or np.any(np.asarray(periods) <= 0):
        raise ValueError("periods and durations must be positive")
    time, flux, error = curve.time, curve.flux, curve.error
    median = np.median(flux)
    y = flux - median
    weight = np.minimum(1 / error**2, np.quantile(1 / error**2, 0.99))
    # Constant/near-constant errors are common in synthetic data; weighting has no effect there.
    weight /= np.median(weight)
    candidates = []
    evaluated = set()
    def evaluate(period):
        if period <= np.min(durations) or time[-1] - time[0] < period or period in evaluated:
            return
        evaluated.add(period)
        result = _bls_period(time, y, weight, period, durations, bins)
        if result is None:
            return
        power, relative_epoch, duration, depth = result
        epoch = time[0] + relative_epoch
        epoch = time[0] + ((epoch - time[0] + period/2) % period) - period/2
        # Refine within the phase bin to improve epoch/period matching at long baselines.
        offsets = phase(time, period, epoch)
        if np.any(np.abs(offsets) < duration/2):
            event_time = np.floor((time-epoch)/period+0.5).astype(int)
            if len(np.unique(event_time[np.abs(offsets) < duration/2])) >= min_transits:
                candidate = diagnostics(time, flux, error, period, epoch, duration, curve.dt, power)
                if candidate is not None and candidate.transit_count >= min_transits:
                    candidates.append(candidate)
    for period in periods:
        evaluate(period)
    if not candidates:
        return None
    # Frequency refinement removes coarse-grid bias and allows reliable matching tolerances.
    top = sorted(candidates, key=lambda c: c.power, reverse=True)[:3]
    frequencies = np.sort(1/np.asarray(periods))
    for candidate in top:
        f = 1/candidate.period
        index = np.searchsorted(frequencies, f)
        neighbors = frequencies[max(0, index-1):min(len(frequencies), index+2)]
        step = float(np.max(np.diff(neighbors))) if len(neighbors) > 1 else 0.001
        for delta in np.linspace(-step, step, 13):
            if f+delta > 0:
                evaluate(1/(f+delta))
    return max(candidates, key=lambda c: c.power)


def matches(candidate, planet, period_tolerance=0.01, epoch_tolerance=0.02):
    if candidate is None:
        return False
    if period_tolerance < 0 or epoch_tolerance < 0:
        raise ValueError("tolerances must be nonnegative")
    period_ok = abs(candidate.period - planet.period) / planet.period <= period_tolerance
    tolerance = max(epoch_tolerance * planet.period, 0.15 * planet.duration)
    return bool(period_ok and abs(phase(candidate.epoch, planet.period, planet.epoch)) <= tolerance)
