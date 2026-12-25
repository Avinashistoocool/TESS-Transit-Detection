"""Light-curve data, masking, segmentation and robust flattening."""
from dataclasses import dataclass, replace
from pathlib import Path
import csv
import numpy as np
from scipy.ndimage import median_filter


@dataclass
class Curve:
    time: np.ndarray
    flux: np.ndarray
    error: np.ndarray
    sector: str = "local"
    cadence: float | None = None

    def __post_init__(self):
        self.time = np.asarray(self.time, dtype=float)
        self.flux = np.asarray(self.flux, dtype=float)
        self.error = np.asarray(self.error, dtype=float)
        if self.time.ndim != 1 or self.flux.shape != self.time.shape or self.error.shape != self.time.shape:
            raise ValueError("time, flux and error must be equal-length 1-D arrays")
        if self.cadence is not None and (not np.isfinite(self.cadence) or self.cadence <= 0):
            raise ValueError("cadence must be positive")

    @property
    def dt(self):
        if self.cadence is not None:
            return self.cadence
        if len(self.time) < 2:
            return 0.0
        differences = np.diff(np.sort(self.time))
        differences = differences[differences > 0]
        return float(np.median(differences)) if len(differences) else 0.0

    def mask(self, mask):
        return replace(self, time=self.time[mask], flux=self.flux[mask], error=self.error[mask])

    def segments(self, gap_factor=5.0):
        if not len(self.time):
            return []
        if gap_factor < 1:
            raise ValueError("gap_factor must be >= 1")
        dt = self.dt
        breaks = np.where(np.diff(self.time) > max(dt * gap_factor, 1e-10))[0] + 1 if dt else []
        return [self.mask(np.arange(a, b)) for a, b in zip([0, *breaks], [*breaks, len(self.time)])]


def clean_curve(curve, quality=None, quality_mask=None):
    if quality is not None:
        quality = np.asarray(quality)
        if quality.shape != curve.time.shape:
            raise ValueError("quality must match time")
    if quality_mask is not None:
        quality_mask = np.asarray(quality_mask, dtype=bool)
        if quality_mask.shape != curve.time.shape:
            raise ValueError("quality_mask must match time")
    finite = np.isfinite(curve.time) & np.isfinite(curve.flux) & np.isfinite(curve.error)
    valid = finite & (curve.error > 0)
    if quality is not None:
        valid &= np.isfinite(quality) & (quality == 0)
    if quality_mask is not None:
        valid &= quality_mask
    valid &= (curve.flux != 0)
    curve = curve.mask(valid)
    order = np.argsort(curve.time, kind="stable")
    curve = curve.mask(order)
    if len(curve.time):
        curve = curve.mask(np.r_[True, np.diff(curve.time) > 0])
    return curve


def robust_sigma(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    if len(values) < 2:
        return float("nan")
    return float(1.4826 * np.median(np.abs(values - np.median(values))))


def flatten(curve, window=1.0, sigma_clip=4.0, iterations=2, gap_factor=5.0):
    if window <= 0 or sigma_clip <= 0 or iterations < 0:
        raise ValueError("window and sigma_clip must be positive; iterations nonnegative")
    if len(curve.time) < 3:
        return replace(curve, flux=curve.flux.copy(), error=curve.error.copy())
    parts = []
    for part in curve.segments(gap_factor):
        if len(part.time) < 3:
            parts.append(replace(part, flux=np.ones(len(part.time)), error=part.error / np.maximum(np.abs(part.flux), 1e-20)))
            continue
        dt = part.dt
        if not dt:
            raise ValueError("cannot infer cadence")
        size = max(3, int(round(window / dt)) | 1)
        size = min(size, len(part.time) if len(part.time) % 2 else len(part.time) - 1)
        if size < 3:
            size = 3
        x = part.flux.copy()
        for _ in range(iterations):
            trend = median_filter(x, size=size, mode="nearest")
            residual = part.flux - trend
            sigma = robust_sigma(residual)
            if not np.isfinite(sigma) or sigma <= 0:
                break
            mask = np.abs(residual - np.median(residual)) > sigma_clip * sigma
            x = np.where(mask, trend, part.flux)
        trend = median_filter(x, size=size, mode="nearest")
        if not np.all(np.isfinite(trend)) or np.any(trend <= 0):
            raise ValueError("nonpositive or nonfinite flattening trend")
        parts.append(replace(part, flux=part.flux / trend, error=part.error / trend))
    return concatenate(parts)


def concatenate(curves):
    curves = [c for c in curves if len(c.time)]
    if not curves:
        return Curve(np.array([]), np.array([]), np.array([]))
    time = np.concatenate([c.time for c in curves])
    flux = np.concatenate([c.flux for c in curves])
    error = np.concatenate([c.error for c in curves])
    cadence = float(np.median([c.dt for c in curves if c.dt > 0])) if curves else None
    return Curve(time, flux, error, "+".join(str(c.sector) for c in curves), cadence)


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        names = {n.strip().lower(): n for n in (reader.fieldnames or [])}
        required = {"time", "flux"}
        if not required.issubset(names):
            raise ValueError("CSV must contain time and flux columns")
        rows = list(reader)
    def col(name, default=None):
        return np.array([float(r[names[name]]) if name in names and r[names[name]].strip() else default for r in rows], dtype=float)
    time, flux = col("time", np.nan), col("flux", np.nan)
    if "error" in names:
        error = col("error", np.nan)
    else:
        sigma = robust_sigma(np.diff(flux)) / np.sqrt(2) if len(flux) > 1 else np.nan
        if not np.isfinite(sigma) or sigma <= 0:
            sigma = max(float(np.nanstd(flux)) if len(flux) else 0, 1e-6)
        error = np.full(len(time), sigma)
    quality = col("quality", 0) if "quality" in names else None
    sector = str(rows[0][names["sector"]]) if "sector" in names and rows else "csv"
    cadence = float(rows[0][names["cadence"]]) if "cadence" in names and rows and rows[0][names["cadence"]].strip() else None
    return clean_curve(Curve(time, flux, error, sector, cadence), quality)


def download_tess(target, sectors=None, author="SPOC", exptime=120, cache=None):
    try:
        import lightkurve as lk
    except ImportError as exc:
        raise RuntimeError("TESS download requires: pip install 'tess-transit[tess]'") from exc
    kwargs = {"mission": "TESS", "author": author, "exptime": exptime}
    if sectors:
        kwargs["sector"] = sectors
    results = lk.search_lightcurve(target, **kwargs)
    if len(results) == 0:
        raise RuntimeError(f"no TESS light curves found for {target} with {kwargs}")
    if len(results) > 1:
        selected = []
        seen = set()
        for index in range(len(results)):
            item = results[index]
            table = item.table
            sector = str(table["sequence_number"][0]) if "sequence_number" in table.colnames else str(table["obs_id"][0]) if "obs_id" in table.colnames else str(index)
            if sector not in seen:
                selected.append(item)
                seen.add(sector)
        results = selected
    else:
        results = [results[0]]
    curves = []
    for item in results:
        # None preserves quality flags so our explicit quality-zero mask is auditable.
        lc = item.download(download_dir=cache, quality_bitmask=None) if cache else item.download(quality_bitmask=None)
        if lc is None:
            raise RuntimeError(f"download returned no data for {target}")
        if "pdcsap_flux" not in lc.columns:
            raise RuntimeError("PDCSAP_FLUX is required; SAP fallback is deliberately disabled")
        def values(column):
            data = lc[column]
            try:
                return np.asarray(data.value, dtype=float)
            except AttributeError:
                return np.asarray(data, dtype=float)
        time = np.asarray(lc.time.jd, dtype=float) - 2457000.0
        flux = values("pdcsap_flux")
        err = values("pdcsap_flux_err")
        quality = values("quality") if "quality" in lc.columns else np.zeros(len(time))
        cadence = float(lc.meta.get("TIMEDEL", 0)) if lc.meta else 0.0
        if cadence <= 0 and len(time) > 1:
            cadence = float(np.median(np.diff(time)[np.diff(time) > 0]))
        sector = str(lc.meta.get("SECTOR", getattr(item, "mission", "TESS"))) if lc.meta else "TESS"
        if lc.meta and "TICID" in lc.meta:
            sector = str(lc.meta.get("SECTOR", sector))
        curves.append(clean_curve(Curve(time, flux, err, sector, cadence or None), quality))
    curves = sorted(curves, key=lambda c: c.time[0] if len(c.time) else np.inf)
    if not curves or not any(len(c.time) for c in curves):
        raise RuntimeError("no finite, quality-zero PDCSAP points remained")
    return curves
