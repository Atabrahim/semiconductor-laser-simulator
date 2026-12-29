import numpy as np
import pytest
from scipy.constants import e

from laser_sim.cavity import Laser
from laser_sim.dynamics import rates, steady, turn_on


def test_balance_and_clamping():
    d = Laser()
    for multiple in [0.5, 1, 2]:
        current = d.threshold_A * multiple
        n, p = steady(d, current)
        total, stim, seed = rates(d, n)
        assert total + stim * p == pytest.approx(current / e, rel=1e-10)
        assert seed + stim * p == pytest.approx(p / d.lifetime_s, rel=1e-10)
        assert 0 < n < d.threshold_m2
    assert n == pytest.approx(d.threshold_m2, rel=1e-5)
    conversion = d.energy_eV * d.mirror_m1 / d.loss_m1
    ideal = conversion * d.threshold_A
    correction = conversion * e * (d.threshold_A / e - total + seed)
    assert 0 < correction < ideal * 3e-5
    assert d.output_W(p) - ideal == pytest.approx(correction, rel=1e-8, abs=1e-15)


def test_turn_on_convergence():
    d = Laser()
    current = 2 * d.threshold_A
    t = np.linspace(0, 15e-9, 3001)
    n, p = turn_on(d, current, t)
    n2, p2 = turn_on(d, current, t, points=801, method="BDF", rtol=1e-8)
    expected = steady(d, current)
    assert (n[-1], p[-1]) == pytest.approx(expected, rel=1e-6)
    assert np.max(abs(p - p2)) / p.max() < 1e-3
    assert np.max(abs(n - n2)) / n.max() < 1e-4
    assert p.max() > p[-1] > p[0] == 0
    with pytest.raises(ValueError):
        turn_on(d, current, [0, 0])
