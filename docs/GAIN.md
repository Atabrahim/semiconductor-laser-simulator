# Quantum-well gain and spontaneous emission

For photon energy E = ħω in joules, each allowed electron/heavy-hole pair
has excess energy u = E − Eg − Ee − Eh. Convert all input energies from eV
by multiplying by the elementary charge q. The edge energies are defined in
[MODEL.md](MODEL.md). Conservation of in-plane momentum partitions u ≥ 0
as u mr/me and u mr/mh, with in-plane masses in kg and 1/mr = 1/me + 1/mh.
For u < 0 there is no contribution. Opposite parities have zero overlap.

For TE light define the coefficient per pair (m⁻¹)

    C = π q² |pTE|² D O / (n c ε0 m0² ω)
    D = mr/(π ħ² Lw),   |pTE|² = m0 Ep/4.

D counts spin once (J⁻¹ m⁻³), O is squared envelope overlap, Lw well width
(m), m0 free electron mass, c vacuum light speed, ε0 vacuum permittivity.
Use [Vurgaftman et al.](https://doi.org/10.1063/1.1368156) Ep = 28.8 eV
rather than the 25.7 eV table in [Rana ch. 10](https://courses.cit.cornell.edu/ece533/Lectures/handout10.pdf).
Gain scales linearly with this choice. Approximate n = 3.6
([GaAs index context](https://edoc.ub.uni-muenchen.de/8639/1/Martin_Kroner.pdf)).
Both are fixed across temperature; gap and occupations vary.

Stimulated emission contributes C fe fh and absorption C (1−fe)(1−fh),
where fe and fh are electron and hole occupations at the partitioned energies.
Their difference summed over pairs gives material gain g. Transparency occurs
at Fn−Fp = E for an allowed transition. Above that splitting there is inversion.
Modal gain is Γg for confinement fraction Γ. Divide by 100 for cm⁻¹;
the ideal intensity multiplier over distance z (m) is exp(Γgz).

Spontaneous emission requires no incident photon. In a homogeneous medium
sum ∫ D A fe fh du over each pair (m⁻³ s⁻¹), with Einstein rate
A = n q² ω (2 |pTE|²) O / (3π ε0 ħ m0² c³) in s⁻¹ for two in-plane
dipole components. Gauss–Legendre integration extends 40 kBT above
max(0, Fn−Fp−Eg−Ee−Eh). Tests compare with adaptive photon-mode counting
(2/3 angular average), doubled order, empty-well absorption expressed with
the fine structure constant, and detailed balance across transparency.
These share microscopic assumptions and cannot establish experimental accuracy.
Sharp steps exclude linewidth, excitons, light holes, many-body effects,
barrier escape and changes in optical mode density.
