# One prescribed Fabry–Perot mode

Numerical scenario, not measured: five identical 8 nm wells, stripe width W =
2 µm, cavity length L = 500 µm, total well confinement Γ = 0.05, two power
reflectivities R1 = R2 = 0.30, internal loss αi = 1500 m⁻¹, ideal injection
η = 1. Treat group index ng as 3.6 (ignore dispersion). Select a fixed
1.49 eV TE mode near the 300 K edge; assume resonance, do not solve phase
or choose the highest gain mode. Geometry, Γ and losses are design inputs.
[Rana ch. 11](https://courses.cit.cornell.edu/ece533/Lectures/handout11.pdf)
provides the rate conventions and a separate InGaAsP cavity benchmark:
using its ng = 3.4 and Γ = 0.07 reproduces ~24 cm⁻¹ mirror loss, 2.9 ps
lifetime and 558 cm⁻¹ threshold gain. No InGaAsP recombination data used.

Round-trip power ratio R1 R2 exp[2L(Γg−αi)] reaches unity when material
gain g = (αi+αm)/Γ, αm = −ln(R1 R2)/(2L). All coefficients in m⁻¹.
Group speed v = c/ng (m/s), photon lifetime τ = 1/[v(αi+αm)] (s).
Solve for per-well sheet density ns (m⁻²) by Brent bracketing before either
chemical potential reaches its barrier. Thermal escape can matter even earlier.
For well count M, width Lw and volume Va = L W M Lw, radiative-only
threshold current Ith = q Va Rsp(ns)/η (A); Jth = Ith/(LW) (A/m²).
Rsp is the all-mode rate in GAIN.md. For P photons, both mirrors together
emit P v αm E watts (E in joules). Neglect scattering at the facets.
