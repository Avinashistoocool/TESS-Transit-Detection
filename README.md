# TESS transit detection & injection–recovery

A portable Python 3.10+ command-line project to search TESS PDCSAP light curves and measure **what this pipeline actually recovers** across radius and period, rather than relying on known planets. It includes an offline deterministic demo, unit tests, CSV/JSON reports and headless plots. No real TESS result is bundled.

## Install

```bash
python -m venv .venv
# macOS/Linux: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install -e .
python -m pip install -e ".[test]"
python -m pytest -q
```

For real downloads (network and MAST access required): `python -m pip install -e ".[tess]"`. Core dependencies: NumPy 1.23–2.x, SciPy 1.9–1.x and Matplotlib 3.6–3.x; optional Lightkurve 2.4–2.x and Astropy 5.3–7.x; tests use pytest 7–9.x. `python -m tess_transit --help` works without installation when `PYTHONPATH=src` (PowerShell: `$env:PYTHONPATH='src'`). The installed console command is `tess-transit`.

## Offline demo

```bash
python -m tess_transit demo --config examples/demo.json --output examples/demo
```

A 27-day synthetic single-sector curve, 0.005-day cadence, realistic 400 ppm white noise, slow variability (7.3- and 12.8-day components) and a downlink-like gap; its 2.5-day flattening window suppresses that variability. The configured demonstration runs 36 injected trials plus 8 null trials (3 radii × 3 periods × 4 trials), with SNR 11 to illustrate a stricter demo threshold; no TESS access is needed. It is a smoke test, **not** a statistical claim. For a scientific grid, use hundreds of trials per cell, appropriate cadence/noise, and a realistic target-specific duration and exposure. The demo produces `recovery.png`, `recovery_observable.png`, `example_phase.png` when a recovery exists, `recovery.csv`, `trials.csv`, `null.csv`, and `report.json`. `examples/demo/` is generated and ignored by Git.

## Real TESS detection / injection

```bash
python -m tess_transit detect --target "TIC 261136679" --sectors 1 2 --author SPOC --exptime 120 --output output/detect
python -m tess_transit inject --target "TIC 261136679" --sectors 1 --author SPOC --exptime 120 --config examples/demo.json --trials 100 --null-trials 100 --output output/inject
# For adjacent, compatible sectors only, if a common period/epoch is scientifically justified:
python -m tess_transit detect --target "TIC 261136679" --sectors 1 2 --stitch --max-stitch-gap 30 --output output/stitched
```

The example TIC is a command template, not a fetched result. MAST downloads via `lightkurve.search_lightcurve`, with `author=SPOC`, `mission=TESS`, and `exptime=120` by default. Select 20/200/600/1800 second products only if available. `--cache` sets a Lightkurve download directory. The downloader chooses the first matching product per sector and fails clearly when there is no result or PDCSAP is absent; it never falls back to SAP. `quality=0` only, finite time/flux/error, positive errors and positive nonzero flux are retained; duplicate times are removed. Real download behavior is not validated without the optional dependencies and network. CSV input is supported for fully offline target data:

```bash
python -m tess_transit detect --csv path/to/curve.csv --output output/local
```

Columns: `time,flux,error[,quality,sector,cadence]`. Use BTJD days (`JD - 2457000`); `error` is positive flux uncertainty and `cadence` is days. If omitted, error is estimated by differencing and cadence from positive time differences. CSV input is a single sector; use separate runs for multiple CSVs. `--known known.json` is an optional **comparison only**; it is not used for search, injection or thresholds. JSON example: `{"period": 3.2, "epoch": 1325.1, "duration": 0.12, "radius": 2.0}`. Epoch must share the data time system.

## Pipeline and scientific interpretation

- Separate sectors are flattened and searched independently by default. Intra-sector gaps larger than `gap_factor × cadence` (default 5) break flattening; no interpolation across gaps. `--stitch` explicitly allows adjacent, cadence-compatible sectors with gap ≤ `--max-stitch-gap` days (default 30); overlapping cadences are deduplicated, keeping the lower error. Joint search is a global phase-coherent BLS search, not a join/interpolation of disjoint data. Reject incompatible sectors, or run separate detection groups. Injection requires exactly one group: select one sector or explicitly justify stitching.
- Flattening: segment-wise rolling median, iterative symmetric MAD clipping and a configurable 1-day default window; transit depth can still be attenuated. For long transits increase the window, inspect folded diagnostics, and calibrate recovery; clipping is deliberately symmetric to avoid blindly erasing deep points. The median is normalized to one and errors scaled by the same trend.
- BLS: a weighted box least-squares grid in frequency, searching configured durations (default 0.05–0.25 days); circular phase binning (default 2,000 bins) includes gaps without assigning flux to them. The strongest accepted candidate is used, not an alias or a list of planets. Use `--frequency-step` for explicit frequency resolution; otherwise the automatic step is `min(0.01, 0.05 / baseline)` d⁻¹, capped at `--max-periods` (3,000 default), with up to 25% extra integer-period anchors (independent of injected periods). Use `--bins` to resolve duration at long periods. Search covers `--min-period` to `--max-period`. The detection command emits `group_<i>_phase.png` and `detection.json` per group. BLS does not model correlated noise or multiple simultaneous planets.
- Injection: a deterministic `numpy.random.default_rng(seed)` generates independent uniformly sampled epochs in `[0,P)` and impact parameters in `[0,impact_max)` (default 0.95). `--shape trapezoid` (default) uses analytic circular overlap; it supplies an impact-dependent ingress and grazing depth, not a full numerical limb-darkened model. `--shape box` is available. Planet radii are Earth radii; stellar radius/mass are solar units. The default fixed duration is 0.12 d; for a realistic grid, choose period-dependent duration in a custom config/workflow or use a broad BLS duration grid and validate its assumptions. `--exposure` (days) is available as a flag or JSON option; otherwise nominal cadence is used. Integration is Simpson-weighted over an odd number of samples (default 7); it is an approximation and is not a full TESS pixel/response model. Flux is multiplied by `(1 - depth)`, then the *same* flatten/search pipeline reruns.
- **Observable** means at least `min_observed` distinct expected transit events with at least `min_event_points` cadences (default 2 each); cadence/2 is allowed at event edges. This is a data-window criterion, not an SNR criterion. `observed_transits` counts qualifying events. `geometric_probability` is a separate circular-orbit prior `(Rstar+Rp)/a` (capped at 1), using the supplied stellar mass/radius; it is **not** multiplied into the measured recovery. The sampled impact prior is restricted to the injected range (default 0–0.95); the reported fraction is conditional on that injection distribution. The geometric probability can differ from the observed transit-window fraction and must not be substituted for it.
- Detection threshold: positive depth, `SNR >= --snr` (default 7) and at least `--min-transits` distinct events (default 2). SNR is `depth * sqrt(n_in * n_out / (n_in+n_out)) / robust_sigma(out-of-transit)` (MAD), not an independent false-alarm probability; `power` is weighted BLS power. Diagnostics include `odd_depth`, `even_depth`, `odd_even_sigma`, odd/even event counts, transit count, in-transit points, duration, duty cycle and noise. Optional `--odd-even-max` requires a finite odd/even significance ≤ threshold; if absent it is diagnostic only. Detection does not apply a multiple-testing correction; calibrate the threshold on nulls.
- Recovery additionally requires period within `--period-tolerance` (default 1% relative) and circular epoch within `max(epoch_tolerance × period, 0.15 × duration)` (default 2% of period). Harmonics and aliases are not counted as recoveries. If there are fewer than two observable events, a trial remains in the all-trial denominator and is never credited as observable recovery; it may still be detected if the threshold allows it. For a scientific completeness curve, use `min_observed=min_transits` (default 2).
- Null controls shuffle empirical residuals of the original curve after flattening (the trend is preserved), without adding variance. They are deterministic, independent across trials, and the same search/threshold runs. Unmasked real planets, outliers, or correlated noise can affect them; use vetted targets or mask known signals separately before treating FPR as a clean null calibration. A low null count gives wide intervals. `false_positive_rate` counts threshold-passing null detections, not period matches.
- `recovery.csv` reports all-trial and observable-only recoveries, their Wilson 95% binomial intervals, trial counts and observed transit totals. `trials.csv` records per-trial matching/observability; `null.csv` records controls. `report.json` includes config, all rows and null summary. The Wilson intervals are approximate and assume independent trials; correlated noise, shared target data and period aliases can violate that assumption. A blank/gray heatmap cell means no observable denominator, not zero recovery. `recovery.png` shows all-trial recovery; `recovery_observable.png` conditions on observability.

## Configuration and development

All `Config` fields in `src/tess_transit/pipeline.py` can be set in JSON (example in `examples/demo.json`); flags override fields. `--no-plots` skips plots for headless/batch operation. `--help` is available at each command. `python -m pytest -q` tests core transit shapes, BLS, matching, gaps, injection, metrics and the full offline pipeline. The package has no Git repository assumptions. `.gitignore` excludes generated data, caches, virtual environments and build artifacts.

## Limitations

This is a single-candidate, single-target completeness pipeline. It does not model instrumental systematics, crowding/dilution, eccentricity, stellar variability injection, full transit limb-darkening, target vetting, multi-planet subtraction, multi-target population priors or astrophysical false positives. Stellar/planet parameters are inputs, not inferred. SNR is empirical; inspect folded data and odd/even depths. The grid is conditional on injected parameters, cadence, observing window and thresholds; it is not an occurrence-rate measurement. Do not report real TESS recovery without a fetched run, adequate trials and target-specific parameter choices. No network call is made by the offline demo.
