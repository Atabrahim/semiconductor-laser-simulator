"""Cross-check TE gain and total radiative rate."""

from itertools import pairwise

import numpy as np
import pytest
from scipy.constants import Boltzmann, alpha, c, e, hbar
from scipy.integrate import quad

from laser_sim.gain import QuantumWellGain

model = QuantumWellGain()
edge = model.material.bandgap_eV + sum(model.transitions[0][:2])


def test_empty_well():
    energy = edge + 0.001
    expected = (
        np.pi
        * alpha
        * model.reduced_mass
        * 28.8
        / energy
        / (3.6 * 8e-9)
        * model.transitions[0][2]
    )
    result = model.spectrum([edge - 0.001, energy], 0)
    assert result.net_m1 == pytest.approx([0, -expected], rel=2e-9)
    assert not result.emission_m1.any()
    assert len(model.transitions) == sum(
        a.parity == b.parity for a in model.electrons for b in model.holes
    )


def test_transparency():
    splitting = model.material.bandgap_eV + sum(model.chemical_potentials_eV(2e16))
    assert splitting > edge + 0.005
    energies = splitting + np.array([-0.003, 0, 0.003])
    r = model.spectrum(energies, 2e16)
    assert r.net_m1[0] > 0 > r.net_m1[2]
    assert abs(r.net_m1[1]) < 1e-8
    assert r.emission_m1 / r.absorption_m1 == pytest.approx(
        np.exp((splitting - energies) * e / (Boltzmann * 300)), rel=1e-12
    )


def test_photon_dos():
    edges = sorted({model.material.bandgap_eV + a + b for a, b, _ in model.transitions})

    def integrand(energy):
        emission = float(model.spectrum(energy, 1e16).emission_m1)
        return 2 / 3 * 3.6**2 * (energy * e) ** 2 / (np.pi**2 * hbar**3 * c**2) * emission * e

    independent = sum(
        quad(integrand, a, b, epsabs=0, epsrel=2e-9)[0]
        for a, b in pairwise(edges + [edges[-1] + 2])
    )
    rate = model.radiative_rate_m3_s(1e16)
    assert rate == pytest.approx(independent, rel=2e-8)
    assert rate == pytest.approx(model.radiative_rate_m3_s(1e16, 256), rel=1e-9)
    assert model.radiative_rate_m3_s(0) == 0


def test_density_and_domain():
    assert np.all(
        np.diff([model.spectrum(edge + 0.01, n).net_m1 for n in [0, 1e15, 1e16, 3e16]]) > 0
    )
    for energy in [0, -1, np.inf, np.nan]:
        with pytest.raises(ValueError):
            model.spectrum(energy, 1e16)
    with pytest.raises(ValueError):
        model.radiative_rate_m3_s(1e16, 3)
