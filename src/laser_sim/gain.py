"""Sharp-edge TE heavy-hole coefficients in m^-1. See docs/GAIN.md."""

from dataclasses import dataclass, field
from functools import cached_property, lru_cache

import numpy as np
from scipy.constants import Boltzmann, c, epsilon_0, hbar
from scipy.constants import e as q
from scipy.constants import m_e as m0
from scipy.special import roots_legendre

from .materials import GaAsAlGaAs, positive
from .populations import occupation, quasi_fermi_eV
from .quantum import finite_well, overlap_squared

_quadrature = lru_cache(8)(roots_legendre)


@dataclass(frozen=True)
class GainSpectrum:
    net_m1: np.ndarray
    emission_m1: np.ndarray
    absorption_m1: np.ndarray


@dataclass(frozen=True)
class QuantumWellGain:
    """Single well; confinement is applied separately by the cavity."""

    material: GaAsAlGaAs = field(default_factory=GaAsAlGaAs)
    width_m: float = 8e-9
    refractive_index: float = 3.6
    kane_energy_eV: float = 28.8

    def __post_init__(self):
        for name in ("width_m", "refractive_index", "kane_energy_eV"):
            positive(getattr(self, name), name)

    @cached_property
    def electrons(self):
        m = self.material
        return finite_well(
            self.width_m, m.electron_barrier_eV, m.electron_mass, m.electron_barrier_mass
        )

    @cached_property
    def holes(self):
        m = self.material
        return finite_well(
            self.width_m, m.hole_barrier_eV, m.hole_mass_z, m.hole_barrier_mass_z
        )

    @cached_property
    def transitions(self):
        """Electron and hole edges (eV) and squared envelope overlap."""
        return tuple(
            (a.energy_eV, b.energy_eV, overlap_squared(a, b))
            for a in self.electrons
            for b in self.holes
            if a.parity == b.parity
        )

    @property
    def reduced_mass(self):
        return 1 / (1 / self.material.electron_mass + 1 / self.material.hole_mass_parallel)

    @property
    def joint_dos_J_m3(self):
        return self.reduced_mass * m0 / (np.pi * hbar**2 * self.width_m)

    @property
    def momentum_TE_squared(self):
        return m0 * self.kane_energy_eV * q / 4

    def chemical_potentials_eV(self, sheet_density_m2):
        m = self.material
        return tuple(
            quasi_fermi_eV(
                sheet_density_m2, [s.energy_eV for s in states], mass, m.temperature_K
            )
            for states, mass in (
                (self.electrons, m.electron_mass),
                (self.holes, m.hole_mass_parallel),
            )
        )

    def _occupations(self, mu, edge_e, edge_h, kinetic_eV):
        m = self.material
        return (
            occupation(
                edge_e + kinetic_eV * self.reduced_mass / m.electron_mass,
                mu[0],
                m.temperature_K,
            ),
            occupation(
                edge_h + kinetic_eV * self.reduced_mass / m.hole_mass_parallel,
                mu[1],
                m.temperature_K,
            ),
        )

    def spectrum(self, photon_energy_eV, sheet_density_m2) -> GainSpectrum:
        """Right-sided steps at allowed transitions; no optical broadening."""
        energy = np.asarray(photon_energy_eV, float)
        if not np.all(np.isfinite(energy)) or np.any(energy <= 0):
            raise ValueError("Expected finite positive photon energy (eV)")
        mu = self.chemical_potentials_eV(sheet_density_m2)
        omega = energy * q / hbar
        scale = (
            np.pi
            * q**2
            * self.momentum_TE_squared
            * self.joint_dos_J_m3
            / (self.refractive_index * c * epsilon_0 * m0**2 * omega)
        )
        emission, absorption = np.zeros_like(energy), np.zeros_like(energy)
        for a, b, overlap in self.transitions:
            excess = energy - (self.material.bandgap_eV + a + b)
            fe, fh = self._occupations(mu, a, b, np.maximum(excess, 0))
            weight = scale * overlap * (excess >= 0)
            emission += weight * fe * fh
            absorption += weight * (1 - fe) * (1 - fh)
        return GainSpectrum(emission - absorption, emission, absorption)

    def radiative_rate_m3_s(self, sheet_density_m2, quadrature_order=128) -> float:
        """Occupied pairs times Einstein A in a homogeneous optical medium."""
        if not isinstance(quadrature_order, int) or quadrature_order < 16:
            raise ValueError("Expected integer quadrature order >=16")
        mu = self.chemical_potentials_eV(sheet_density_m2)
        if sheet_density_m2 == 0:
            return 0.0
        nodes, weights = _quadrature(quadrature_order)
        thermal_eV = Boltzmann * self.material.temperature_K / q
        total = 0.0
        for a, b, overlap in self.transitions:
            upper = max(sum(mu) - a - b, 0) + 40 * thermal_eV
            kinetic = (nodes + 1) * upper / 2
            fe, fh = self._occupations(mu, a, b, kinetic)
            omega = (self.material.bandgap_eV + a + b + kinetic) * q / hbar
            einstein_A = (
                self.refractive_index
                * q**2
                * omega
                * 2
                * self.momentum_TE_squared
                * overlap
                / (3 * np.pi * epsilon_0 * hbar * m0**2 * c**3)
            )
            total += self.joint_dos_J_m3 * q * upper / 2 * np.dot(weights, einstein_A * fe * fh)
        return float(total)
