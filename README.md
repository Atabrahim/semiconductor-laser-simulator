# Semiconductor Laser Simulator

How much current makes a GaAs/AlGaAs quantum-well laser overcome its cavity losses?
This Python model connects confined states, carrier filling and TE gain to
threshold, emitted power and turn-on dynamics.

![Modelled gain, light-current curve, relaxation and cavity sensitivity](docs/study.png)

**Numerical example, not measurements.** Five 8 nm wells, 30% Al barriers,
2 µm stripe, 500 µm cavity unless varied, Γ = 5%, 30% facets, 15 cm⁻¹
internal loss. The dot marks the 1.49 eV threshold mode. At 300 K the model
needs 781.6 cm⁻¹ material gain and 1.1002 × 10¹² pairs/cm² per well.
Threshold is **5.813 mA** (581.3 A/cm²). At twice threshold the two facets
deliver **5.337 mW** after damped relaxation. Longer cavities reduce mirror
loss per metre; lower threshold density need not mean lower total current.
The temperature scan holds photon energy fixed, so detuning matters.

## Reproduce from the repository root

Use Python 3.11–3.13 in a fresh virtual environment.

```bash
python -m pip install ".[dev]"
python -m laser_sim --output outputs
python -c "from laser_sim.cavity import Laser; print(Laser().threshold_A)"
python -m pytest -q
ruff check src tests
ruff format --check src tests
```

The CLI writes study.png and study.json (SI units, except cavity lengths
keyed in µm). No random inputs or external datasets. For API use only,
NumPy and SciPy suffice. Matplotlib is required for reports.

## Model and evidence

Source lives in src/laser_sim; tests/ contains the numerical checks.
Read the linked notes for equations, units and references.

- [Materials, quantum and populations](docs/MODEL.md): mass-matched finite
  wells, normalized tails and neutral Fermi gases. Independent grid refinement
  and radial momentum integration check energies and state counting.
- [Gain](docs/GAIN.md): vertical heavy-hole transitions and Einstein rates.
  Tests check transparency, absorption and photon-mode integration.
- [Cavity](docs/DEVICE.md): round-trip balance and a textbook benchmark.
- [Dynamics](docs/DYNAMICS.md): direct steady roots versus stiff integration;
  Radau and BDF with different density grids check transient convergence.

The model assumes uniform injection, identical wells, radiative recombination
only and a single prescribed resonant mode. Sharp spectral edges and large
overshoot are idealizations. This is not a calibrated device forecast.
Future work: light-hole mixing, broadening, leakage, heating and multimode effects.

MIT license. AI-assisted implementation and validation. [Progress](docs/PROJECT_PROGRESS.md).
