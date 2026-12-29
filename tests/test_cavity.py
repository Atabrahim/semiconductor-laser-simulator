import math

import pytest

from laser_sim.cavity import Laser


def test_rana_ch11_cavity():
    d = Laser(group_index=3.4, confinement=0.07)
    assert d.mirror_m1 / 100 == pytest.approx(24, abs=0.1)
    assert d.lifetime_s * 1e12 == pytest.approx(2.9, abs=0.05)
    assert d.threshold_gain_m1 / 100 == pytest.approx(558, abs=1)


def test_round_trip():
    d = Laser(reflectivities=(0.23, 0.81))
    for scale in [0.99, 1, 1.01]:
        gain = d.gain.spectrum(d.energy_eV, d.threshold_m2 * scale).net_m1
        power = math.prod(d.reflectivities) * math.exp(
            2 * d.length_m * (d.confinement * gain - d.internal_m1)
        )
        if scale == 1:
            assert power == pytest.approx(1, abs=1e-11)
        else:
            assert (power - 1) * (scale - 1) > 0


def test_geometry_and_domain():
    d = Laser()
    assert Laser(stripe_m=4e-6).threshold_A == pytest.approx(2 * d.threshold_A)
    assert Laser(stripe_m=4e-6).threshold_A_m2 == pytest.approx(d.threshold_A_m2)
    assert Laser(length_m=0.001).threshold_m2 < d.threshold_m2
    with pytest.raises(ValueError, match="unreachable"):
        _ = Laser(energy_eV=1.3).threshold_A
    with pytest.raises(ValueError):
        Laser(reflectivities=(1.01, 0.5))
