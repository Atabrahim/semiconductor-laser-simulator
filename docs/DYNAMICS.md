# Number balance

Use the [device conventions](DEVICE.md). N = ns L W M counts pairs, P counts
photons. Active pair density is N/Va; photon density is PΓ/Va because mode
volume is Va/Γ. With injection current I in A, time in seconds:

    dN/dt = ηI/q − Va Rsp − Γ v g P
    dP/dt = Γ v gem + Γ v g P − P/τ

Here gem is the positive stimulated emission coefficient in GAIN.md (m⁻¹).
One photon equivalent gives the spontaneous mode source Γ v gem (s⁻¹),
already included in total emission. Its ratio to Va Rsp must not exceed one.
Negative net gain returns absorbed photons to pairs. Adding equations cancels
stimulated transfer. No gain compression or nonradiative losses.

Static solution: eliminate P and bracket the resulting residual from empty to
small-signal threshold. Dynamic solution: step from N=P=0 with Radau for
stiff ps photon and ns carrier scales, relative tolerance 1e-7, absolute
1e-11 in N/Nth and 1e-9 photons. Start at τ/10 to avoid an initial solver probe
outside the confined range. PCHIP tables use 401 sheet densities without
extrapolation. BDF with 801 points and tighter tolerance checks both traces.

At twice threshold the default model gives 5.33742 mW versus 5.33727 mW for
perfect clamping without seeding. The difference equals the missing spontaneous
source plus the reduction in total recombination slightly below clamping,
times photon energy and mirror extraction fraction. This is a deterministic
mean-field calculation, not photon statistics or a measured transient.
