"""Exposure-integrated transit shapes and observed-event accounting."""
from dataclasses import dataclass
import numpy as np

R_EARTH_R_SUN = 0.0091577
G = 2942.2062175044193  # (solar radius)^3 / (solar mass * day^2)


@dataclass(frozen=True)
class Planet:
    period: float
    epoch: float
    duration: float
    radius: float
    impact: float = 0.0
    shape: str = "trapezoid"

    def __post_init__(self):
        if not all(np.isfinite([self.period, self.epoch, self.duration, self.radius, self.impact])):
            raise ValueError("planet values must be finite")
        if self.period <= 0 or self.duration <= 0 or self.duration >= self.period or self.radius <= 0:
            raise ValueError("require 0 < duration < period and positive radius")
        if self.impact < 0 or self.impact >= 1:
            raise ValueError("impact must be in [0,1)")
        if self.shape not in ("box", "trapezoid"):
            raise ValueError("shape must be box or trapezoid")


def phase(time, period, epoch):
    return ((np.asarray(time) - epoch + period / 2) % period) - period / 2


def circle_overlap(distance, ratio):
    """Intersection area of unit and radius-ratio circles / unit-circle area."""
    d = np.asarray(distance)
    if ratio <= 0:
        return np.zeros_like(d)
    if ratio >= 1:
        return np.where(d <= ratio - 1, 1.0, np.where(d >= ratio + 1, 0, 1.0))
    d = np.asarray(d, dtype=float)
    result = np.zeros_like(d, dtype=float)
    inside = d <= 1 - ratio
    result[inside] = ratio * ratio
    cross = (d < 1 + ratio) & (d > 1 - ratio)
    x = d[cross]
    a = np.arccos(np.clip((x*x + 1 - ratio*ratio) / (2*x), -1, 1))
    b = np.arccos(np.clip((x*x + ratio*ratio - 1) / (2*x*ratio), -1, 1))
    term = (-x+1+ratio)*(x+1-ratio)*(x-1+ratio)*(x+1+ratio)
    result[cross] = (a + ratio*ratio*b - 0.5*np.sqrt(np.maximum(term, 0))) / np.pi
    return result


def transit_shape(planet, time, star_radius=1.0):
    if not np.isfinite(star_radius) or star_radius <= 0:
        raise ValueError("star_radius must be positive")
    ratio = planet.radius * R_EARTH_R_SUN / star_radius
    if ratio >= 1:
        raise ValueError("planet radius must be smaller than stellar radius")
    p = np.abs(phase(time, planet.period, planet.epoch))
    if planet.shape == "box":
        return (ratio * ratio) * (p < planet.duration / 2).astype(float)
    # T14 is the supplied full duration. The circular overlap gives an impact-dependent
    # ingress and a correct central area even for grazing configurations.
    half = planet.duration / 2
    x = np.clip(p / half, 0, 1)
    denominator = np.sqrt(max(1e-12, (1 + ratio)**2 - planet.impact**2))
    distance = np.sqrt(planet.impact**2 + (x * denominator)**2)
    return circle_overlap(distance, ratio)


def inject(curve, planet, star_radius=1.0, exposure=None, samples=7):
    if samples < 1 or samples % 2 == 0:
        raise ValueError("samples must be an odd positive integer")
    dt = exposure if exposure is not None else curve.dt
    if not np.isfinite(dt) or dt <= 0:
        return curve.flux * (1 - transit_shape(planet, curve.time, star_radius))
    if samples == 1:
        return curve.flux * (1 - transit_shape(planet, curve.time, star_radius))
    offsets = np.linspace(-0.5, 0.5, samples) * dt
    # Composite Simpson integration: samples are exposure centers across the cadence.
    weights = np.ones(samples)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    weights /= weights.sum()
    model = sum(w * transit_shape(planet, curve.time + offset, star_radius) for w, offset in zip(weights, offsets))
    return curve.flux * (1 - model)


def event_indices(time, period, epoch, duration, cadence, min_points=2):
    time = np.asarray(time)
    if not len(time):
        return {}, 0
    indices = np.floor((time - epoch) / period + 0.5).astype(int)
    offsets = np.abs(phase(time, period, epoch))
    inside = offsets <= duration / 2 + (cadence / 2 if cadence > 0 else 0)
    events = {}
    for index in np.unique(indices[inside]):
        points = np.where(inside & (indices == index))[0]
        if len(points) >= min_points:
            events[int(index)] = points
    all_indices = np.unique(indices[inside])
    return events, int(len(all_indices))


def geometric_probability(period, star_radius=1.0, star_mass=1.0, planet_radius=1.0):
    if min(period, star_radius, star_mass) <= 0 or planet_radius <= 0:
        raise ValueError("period, stellar mass/radius and planet radius must be positive")
    a = (G * star_mass * period**2 / (4 * np.pi**2)) ** (1/3)
    ratio = planet_radius * R_EARTH_R_SUN / star_radius
    return min(1.0, (1 + ratio) * star_radius / a)
