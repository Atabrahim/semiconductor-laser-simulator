"""Spatially averaged pair and photon number balance."""

import numpy as np
from scipy.constants import e
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

from .cavity import Laser
from .materials import positive


def rates(device: Laser, sheet_m2):
    """Total recombination, stimulated rate per photon, spontaneous mode source (SI)."""
    spectrum = device.gain.spectrum(device.energy_eV, sheet_m2)
    coupling = device.velocity_m_s * device.confinement
    total = device.volume_m3 * device.gain.radiative_rate_m3_s(sheet_m2)
    seed = coupling * float(spectrum.emission_m1)
    if seed > total:
        raise ValueError("Mode source exceeds total emission; invalid cavity volume")
    return total, coupling * float(spectrum.net_m1), seed


def steady(device: Laser, current_A):
    """Return sheet density per well (m^-2) and photon number."""
    if current_A == 0:
        return 0.0, 0.0
    injection = positive(current_A, "current_A") * device.injection_efficiency / e
    loss = 1 / device.lifetime_s

    def balance(sheet):
        total, stim, seed = rates(device, sheet)
        return (total - injection) * (loss - stim) + stim * seed

    sheet = brentq(balance, 0, device.threshold_m2)
    total, stim, seed = rates(device, sheet)
    return sheet, (injection - total + seed) / loss if stim > 0 else seed / (loss - stim)


def turn_on(device: Laser, current_A, time_s, *, points=401, method="Radau", rtol=1e-7):
    """Step from empty cavity. Return per-well sheet m^-2 and photon number arrays."""
    t = np.asarray(time_s, float)
    if (
        t.ndim != 1
        or t.size < 2
        or t[0] != 0
        or not np.isfinite(t).all()
        or np.any(np.diff(t) <= 0)
    ):
        raise ValueError("Provide increasing times from zero")
    injection = positive(current_A, "current_A") * device.injection_efficiency / e
    grid = np.linspace(0, device.density_limit_m2, points)
    table = PchipInterpolator(grid, [rates(device, n) for n in grid], extrapolate=False)
    pairs = device.threshold_m2 * device.area_m2 * device.wells

    def rhs(_, state):
        sheet = max(state[0], 0) * device.threshold_m2
        if sheet > grid[-1]:
            raise ValueError("Exceeded confinement limit")
        total, stim, seed = table(sheet)
        transfer = stim * state[1]
        return [
            (injection - total - transfer) / pairs,
            seed + transfer - state[1] / device.lifetime_s,
        ]

    sol = solve_ivp(
        rhs,
        (0, t[-1]),
        [0.0, 0.0],
        method=method,
        first_step=min(device.lifetime_s / 10, t[-1]),
        rtol=rtol,
        atol=[1e-11, 1e-9],
        t_eval=t,
    )
    if not sol.success or np.any(sol.y < 0):
        raise RuntimeError("Integration failed or returned negative populations")
    return sol.y[0] * device.threshold_m2, sol.y[1]
