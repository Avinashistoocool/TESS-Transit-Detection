"""Recovery and false-positive summaries with binomial intervals."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.stats import beta


def wilson(k, n, confidence=0.95):
    if n < 0 or not 0 <= k <= n or not 0 < confidence < 1:
        raise ValueError("invalid binomial count or confidence")
    if n == 0:
        return (None, None)
    from scipy.special import ndtri
    z = ndtri((1 + confidence) / 2)
    p = k/n
    center = (p + z*z/(2*n))/(1+z*z/n)
    half = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n))/(1+z*z/n)
    return max(0.0, float(center-half)), min(1.0, float(center+half))


def clopper_pearson(k, n, confidence=0.95):
    if n < 0 or not 0 <= k <= n or not 0 < confidence < 1:
        raise ValueError("invalid binomial count or confidence")
    if not n:
        return None, None
    alpha = 1-confidence
    return float(beta.ppf(alpha/2, k, n-k+1)) if k else 0.0, float(beta.ppf(1-alpha/2, k+1, n-k)) if k < n else 1.0


def summarize(trials, confidence=0.95):
    grid = {}
    for t in trials:
        key = (t['radius'], t['period'])
        if key not in grid:
            grid[key] = {'radius': key[0], 'period': key[1], 'trials': 0, 'observable': 0, 'recovered': 0, 'recovered_observable': 0, 'observed_transits': 0, 'geometric_probability': t.get('geometric_probability')}
        g = grid[key]
        g['trials'] += 1
        g['observable'] += int(t['observable'])
        g['recovered'] += int(t['recovered'])
        g['recovered_observable'] += int(t['recovered'] and t['observable'])
        g['observed_transits'] += t['observed_transits']
    for g in grid.values():
        g['recovery'] = g['recovered']/g['trials'] if g['trials'] else None
        g['recovery_observable'] = g['recovered_observable']/g['observable'] if g['observable'] else None
        g['observable_fraction'] = g['observable']/g['trials'] if g['trials'] else None
        g['interval_low'], g['interval_high'] = wilson(g['recovered'], g['trials'], confidence)
        g['observable_interval_low'], g['observable_interval_high'] = wilson(g['recovered_observable'], g['observable'], confidence)
    return list(grid.values())


def null_summary(nulls, confidence=0.95):
    n = len(nulls)
    k = sum(bool(t['false_positive']) for t in nulls)
    low, high = wilson(k, n, confidence)
    return {'trials': n, 'false_positives': k, 'false_positive_rate': k/n if n else None, 'interval_low': low, 'interval_high': high}


def write_json(path, data):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, indent=2, allow_nan=False), encoding='utf-8')


def write_csv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        return
    fields = list(rows[0])
    with path.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ('' if v is None or isinstance(v, float) and not np.isfinite(v) else v) for k, v in row.items()})


def finite(value):
    if isinstance(value, dict):
        return {k: finite(v) for k, v in value.items()}
    if isinstance(value, list):
        return [finite(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value
