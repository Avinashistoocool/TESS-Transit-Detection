import json
import numpy as np
import pytest
from tess_transit.data import Curve, clean_curve, flatten, read_csv
from tess_transit.metrics import clopper_pearson, null_summary, summarize, wilson
from tess_transit.pipeline import Config, detect, groups, run, synthetic
from tess_transit.search import matches, period_grid, search
from tess_transit.transit import Planet, event_indices, geometric_probability, inject, phase, transit_shape


def curve(period=3.2, radius=4, noise=0.0003, n=18):
    time = np.arange(0, n, 0.01)
    rng = np.random.default_rng(42)
    c = Curve(time, np.ones(len(time)) + rng.normal(0, noise, len(time)), np.full(len(time), noise), 'test', 0.01)
    planet = Planet(period, 0.75, 0.14, radius)
    return Curve(time, inject(c, planet), c.error, 'test', 0.01), planet


def test_clean_and_gap():
    c = Curve([0, 1, 2, 3, 4], [1, np.nan, 1, 1, 1], [0.1, 0.1, 0, 0.1, 0.1], cadence=1)
    out = clean_curve(c, quality=[0, 0, 0, 2, 0])
    assert out.time.tolist() == [0, 4]
    assert len(out.segments()) == 1
    assert len(out.segments(gap_factor=3)) == 2


def test_flatten_does_not_bridge_gap_or_remove_transit():
    c, planet = curve(radius=8, n=8)
    c = Curve(c.time, c.flux * (1+0.01*np.sin(c.time)), c.error, 'test', 0.01)
    flat = flatten(c, window=1.0)
    assert flat.flux[np.abs(phase(c.time, planet.period, planet.epoch)) < 0.04].mean() < 0.997
    gap = np.abs(c.time-4) > 0.3
    assert len(c.mask(gap).segments()) == 2
    assert np.isfinite(flat.flux).all()


def test_transit_depth_shape_and_integration():
    p = Planet(3, 0, 0.2, 4)
    assert transit_shape(p, 0) == pytest.approx((4*0.0091577)**2)
    assert transit_shape(p, 0.2) == 0
    assert transit_shape(p, 0.098) < transit_shape(p, 0)
    c = Curve(np.array([0.0]), np.array([1.0]), np.array([0.001]), cadence=0.2)
    assert inject(c, p, samples=7)[0] > inject(c, p, samples=1)[0]
    box = Planet(3, 0, 0.2, 4, shape='box')
    assert transit_shape(box, 0.09) == transit_shape(box, 0)
    assert transit_shape(box, 0.11) == 0


def test_grazing_and_geometry():
    p = Planet(3, 0, 0.2, 4, 0.99)
    assert 0 < transit_shape(p, 0) < transit_shape(Planet(3, 0, 0.2, 4), 0)
    assert geometric_probability(3) > geometric_probability(9)


def test_observed_events_gap_and_minimum():
    time = np.array([0, 0.01, 3, 3.01, 6])
    events, _ = event_indices(time, 3, 0, 0.1, 0.01, min_points=2)
    assert sorted(events) == [0, 1]


def test_bls_recovery_and_matching():
    c, p = curve()
    periods = period_grid(2.5, 4, 18)
    candidate = search(c, periods, [0.10, 0.14, 0.18], bins=1000)
    assert candidate is not None
    assert matches(candidate, p)
    assert not matches(candidate, Planet(3.7, p.epoch, p.duration, p.radius))
    assert candidate.transit_count >= 5
    assert candidate.snr > 7
    assert candidate.odd_depth > 0 and candidate.even_depth > 0


def test_bls_harmonic_does_not_match():
    c, p = curve(period=3.2)
    candidate = search(c, [6.4], [0.14], bins=1000)
    assert candidate is not None
    assert not matches(candidate, p)


def test_period_grid_and_invalid():
    assert np.all(np.diff(period_grid(1, 10, 27)) > 0)
    with pytest.raises(ValueError):
        Planet(1, 0, 1, 1)
    with pytest.raises(ValueError):
        wilson(2, 1)


def test_metrics_intervals_and_empty():
    assert wilson(0, 0) == (None, None)
    low, high = wilson(2, 10)
    assert 0 < low < 0.2 < high < 1
    assert clopper_pearson(0, 10)[0] == 0
    assert clopper_pearson(10, 10)[1] == 1
    rows = [{'radius': 1, 'period': 2, 'observable': True, 'recovered': True, 'observed_transits': 2}, {'radius': 1, 'period': 2, 'observable': False, 'recovered': False, 'observed_transits': 0}]
    g = summarize(rows)[0]
    assert g['recovery'] == 0.5 and g['recovery_observable'] == 1
    assert null_summary([{'false_positive': True}, {'false_positive': False}])['false_positive_rate'] == 0.5


def test_pipeline_and_nulls(tmp_path):
    config = Config(min_period=2, max_period=4, radii=[4], periods=[3], trials=2, null_trials=2, durations=[0.14], bins=500, max_periods=50, synthetic_days=12, synthetic_cadence=0.01, synthetic_noise=0.0003)
    curve = synthetic(config)
    report = run([curve], config, output=tmp_path, plots=False)
    assert len(report['trials']) == 2 and report['null']['trials'] == 2
    assert all(r['observable'] for r in report['trials'])
    assert all(r['recovered'] for r in report['trials'])
    assert (tmp_path/'trials.csv').exists()
    assert json.loads((tmp_path/'report.json').read_text())['grid'][0]['recovered'] == 2


def test_csv_input(tmp_path):
    path = tmp_path/'curve.csv'
    path.write_text('time,flux,error,quality\n0,1,0.1,0\n1,2,0.1,1\n2,3,0.1,0\n')
    assert read_csv(path).time.tolist() == [0, 2]


def test_grouping_requires_compatible_cadence():
    config = Config(max_stitch_gap=10)
    a = Curve([0, 1, 2], [1, 1, 1], [0.1, 0.1, 0.1], '1', 1)
    b = Curve([5, 6, 7], [1, 1, 1], [0.1, 0.1, 0.1], '2', 1)
    c = Curve([9, 10, 11], [1, 1, 1], [0.1, 0.1, 0.1], '3', 0.5)
    assert len(groups([a,b,c], False, config)) == 3
    assert len(groups([a,b,c], True, config)) == 2
