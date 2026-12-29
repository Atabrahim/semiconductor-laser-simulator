"""Spatially averaged Fabry-Perot scenario, SI except photon energy."""

from dataclasses import dataclass, field
from functools import cached_property
from math import isfinite, log

from scipy.constants import c, e
from scipy.optimize import brentq

from .gain import QuantumWellGain
from .materials import positive
from .populations import sheet_density_m2


@dataclass(frozen=True)
class Laser:
    """Illustrative equal wells and one prescribed TE mode; see docs/DEVICE.md."""

    gain: QuantumWellGain = field(default_factory=QuantumWellGain)
    length_m: float = 500e-6
    stripe_m: float = 2e-6
    wells: int = 5
    confinement: float = 0.05
    reflectivities: tuple[float, float] = (0.3, 0.3)
    internal_m1: float = 1500
    group_index: float = 3.6
    injection_efficiency: float = 1.0
    energy_eV: float = 1.49

    def __post_init__(self):
        for name in ("length_m", "stripe_m", "group_index", "energy_eV"):
            positive(getattr(self, name), name)
        if type(self.wells) is not int or self.wells < 1 or len(self.reflectivities) != 2:
            raise ValueError("Specify positive integer wells and two facets")
        for fraction in (*self.reflectivities, self.confinement, self.injection_efficiency):
            if positive(fraction, "fraction") > 1:
                raise ValueError("Fractions must be at most one")
        if not isfinite(self.internal_m1) or self.internal_m1 < 0 or self.loss_m1 <= 0:
            raise ValueError("Require nonnegative internal and positive total loss")

    @property
    def area_m2(self):
        return self.length_m * self.stripe_m

    @property
    def volume_m3(self):
        return self.area_m2 * self.wells * self.gain.width_m

    @property
    def mirror_m1(self):
        return -sum(map(log, self.reflectivities)) / (2 * self.length_m)

    @property
    def loss_m1(self):
        return self.internal_m1 + self.mirror_m1

    @property
    def velocity_m_s(self):
        return c / self.group_index

    @property
    def lifetime_s(self):
        return 1 / (self.velocity_m_s * self.loss_m1)

    @property
    def threshold_gain_m1(self):
        return self.loss_m1 / self.confinement

    @cached_property
    def density_limit_m2(self):
        """Stop when either chemical potential reaches the barrier."""
        g = self.gain
        m = g.material
        return min(
            sheet_density_m2(barrier, [s.energy_eV for s in states], mass, m.temperature_K)
            for barrier, states, mass in [
                (m.electron_barrier_eV, g.electrons, m.electron_mass),
                (m.hole_barrier_eV, g.holes, m.hole_mass_parallel),
            ]
        )

    @cached_property
    def threshold_m2(self):
        """Small-signal threshold sheet density per well."""

        def residual(density):
            return (
                float(self.gain.spectrum(self.energy_eV, density).net_m1)
                - self.threshold_gain_m1
            )

        if residual(self.density_limit_m2) <= 0:
            raise ValueError("Threshold unreachable within confined model")
        return brentq(residual, 0, self.density_limit_m2)

    @cached_property
    def threshold_A(self):
        return (
            e
            * self.volume_m3
            * self.gain.radiative_rate_m3_s(self.threshold_m2)
            / self.injection_efficiency
        )

    @property
    def threshold_A_m2(self):
        return self.threshold_A / self.area_m2

    def output_W(self, photons):
        """Total escaped power from both mirrors."""
        return photons * self.velocity_m_s * self.mirror_m1 * self.energy_eV * e
