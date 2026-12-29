"""Generate the numerical reference study."""

import argparse
import json
from pathlib import Path

import numpy as np

from .cavity import Laser
from .dynamics import steady, turn_on
from .gain import QuantumWellGain
from .materials import GaAsAlGaAs


def report(folder: Path):
    """Write SI model results and an overview figure; requires plots extra."""
    import matplotlib.pyplot as plt

    folder.mkdir(parents=True, exist_ok=True)
    d = Laser()
    current = np.linspace(0, 2 * d.threshold_A, 41)
    sheet, photons = np.array([steady(d, i) for i in current]).T
    time = np.linspace(0, 6e-9, 3001)
    n, p = turn_on(d, current[-1], time)
    temps = [290, 300, 310, 320]
    lengths = [350, 500, 700]
    study = {
        str(length): [
            Laser(
                length_m=length * 1e-6,
                gain=QuantumWellGain(material=GaAsAlGaAs(temperature_K=t)),
            ).threshold_A_m2
            for t in temps
        ]
        for length in lengths
    }
    data = {
        "threshold_A": d.threshold_A,
        "threshold_m2": d.threshold_m2,
        "temperature_K": temps,
        "threshold_A_m2_by_length_um": study,
        "current_A": current.tolist(),
        "sheet_m2": sheet.tolist(),
        "output_W": d.output_W(photons).tolist(),
        "time_s": time.tolist(),
        "transient_sheet_m2": n.tolist(),
        "photon_density_m3": (p * d.confinement / d.volume_m3).tolist(),
    }
    (folder / "study.json").write_text(json.dumps(data, indent=2, allow_nan=False))
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), layout="constrained")
    a, b, c, f = axes.flat
    energy = np.linspace(1.46, 1.56, 2001)
    for multiple in [0.7, 1, 1.4]:
        a.plot(
            energy,
            d.confinement * d.gain.spectrum(energy, multiple * d.threshold_m2).net_m1 / 100,
            label=f"{multiple:g} × threshold sheet density",
        )
    a.axhline(d.loss_m1 / 100, color="black", ls=":", label="Cavity loss")
    a.scatter([d.energy_eV], [d.loss_m1 / 100], color="black", s=18)
    a.set(xlabel="Photon energy (eV)", ylabel="Modal gain (cm⁻¹)", title="A    Gain at 300 K")
    a.legend(fontsize=8)
    b.plot(current * 1e3, d.output_W(photons) * 1e3, color="teal")
    b.axvline(d.threshold_A * 1e3, ls=":", color="black", label="Small-signal threshold")
    b.set(
        xlabel="Injection (mA)", ylabel="Both facets (mW)", title="B    Steady output at 300 K"
    )
    b.legend()
    c.plot(time * 1e9, n / d.threshold_m2, label="Pairs / threshold")
    c.plot(time * 1e9, p / photons[-1], label="Photons / steady value")
    c.set(
        xlabel="Time (ns)",
        ylabel="Normalized population",
        title="C    Turn-on at twice threshold, 300 K",
    )
    c.legend()
    for length in lengths:
        f.plot(temps, np.array(study[str(length)]) / 1e4, "o-", label=f"{length} µm")
    f.set(
        xlabel="Prescribed temperature (K)",
        ylabel="Threshold current density (A/cm²)",
        title="D    Fixed mode, varying cavity length",
    )
    f.legend()
    for ax in axes.flat:
        ax.grid(alpha=0.18)
    fig.suptitle(
        "GaAs / AlGaAs   •   5 × 8 nm wells   •   1.49 eV mode   |   Simulation", fontsize=15
    )
    fig.savefig(folder / "study.png", dpi=150)
    plt.close(fig)
    print(f"Threshold: {d.threshold_A * 1000:.5f} mA")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("outputs"))
    report(parser.parse_args().output)
