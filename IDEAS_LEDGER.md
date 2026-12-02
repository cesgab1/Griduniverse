# Ideas ledger: every idea, grouped by family, so nothing is re-proposed under a new name
Check here before suggesting anything. A new idea must say which family it belongs to and what is different from the closed tests.

## Family 1. MOND from link mechanics (links stretch, slacken, squish, change length/width, take up slack)
Closed. Uniform loose links (Saturn drift 30-40x too big), connected mosaic (snaps all at once, no square-root law), gap strengths
from geometry (slope 0.34-0.38 vs 0.56), channel geometry for a0 (needs coupling 40-900). `grid_models/`, `fluid/a0_from_channels.py`.
Includes "deeper wells stretch links more, so links respond more strongly" (EMOND-like). Do not re-propose without a new
mechanism for WHY the response changes. The math of EMOND (a0 depends on well depth) is untested, but its grid story is this family.

Spider-web geometry (Coalesce, Oct 2026): Family 1, but new in one respect. A sheet-like (2-D) web spreads the pull over a
circle, not a sphere, so it falls as 1/r -- exactly the deep-MOND law, which no link model so far produced. Requirements:
(a) the switch from 3-D to web-like must happen where the pull drops to a0 (the MOND radius sqrt(GM/a0)); a web of fixed size
gives v^2 ~ M, but galaxies show v^4 ~ M (slope 3.85 +/- 0.09); (b) it must look the same in every direction (round lensing,
polar-ring galaxies), so 'thread density falling as 1/r' rather than one flat sheet. Bonus: a strong outside pull would tighten
the web back to 3-D, which is MOND's external-field effect. Still put in by hand: why the switch is at a0 (same as slack).

Fluid-tube network that thickens with flow (fungus/slime mould; Coalesce, Oct 2026): Family 1, NEW mechanism (adaptive growth,
not static slack). Tubes thickening as sqrt(flux) and saturating give the MOND field equation (AQUAL), the a0 switch radius
and v^4 ~ M automatically; 3-D lattice test passes (slope 1.01, isotropic to 5-10%). Put in: exponent 1/2 and a0. `network/`
Same-fashion geometry comparison (network/README.md): static links give Newton in every geometry. With the flow rule:
mosaic and fungal pass (tie), cubic imprints its axes (~20%, excluded), spider web never Newtonian and centred (excluded).
Earlier mosaic failures were the slack rule's, not the geometry's.
Fluid = contents of the thickened tubes (as the MOND halo): NO (general no-go: tube contents are local in g, the MOND halo
density ~ g/r is not; mosaic test mismatch >= 0.33 in ln). The network models the force law only.
Planks made of fluid with dead space between: the same tubes. (Earlier '10-um channels as light's grid' was a different claim.)

Revisit without MOND (no_mond/README.md section 4): electron twins (doublers) on the mosaic pass, never MOND-dependent (Wilson /
overlap leave exactly one electron); a light twin fermion as ALL dark matter must be >= 200 eV (Pauli, SPARC) and > ~5.7 keV
(Lyman-alpha) -> cold-DM-like, merges with the best fit. Fluid in channels between the layers with its own pressure law fails
without MOND (core-size slope -0.53 vs 0 or +0.5; Jeans length 7 Mpc at recombination); with pressure off it is just CDM.
R2 Tully-Fisher without MOND: abundance-matched CDM halos give slope 2.65 vs observed 3.59 and scatter 0.087 > observed total
0.064 dex; passes only if LCDM galaxy-formation physics fixes it (conditional, not derived). `no_mond/btfr_without_mond.*`
R3 one a0 without MOND: CDM halos give an effective a0 of 1.6e-10 (observed 0.98e-10), drifting 2x with galaxy size; partial pass.
Open issue for the best fit: galaxies are tighter/more regular than halos placed by abundance matching (same as LCDM).

## Family 2. Relativistic base
AeST: closed (fails Solar System by 1e3-1e4; early instability). Khronon: passes (current base). `lorentz/`, `aest_upgrade/`.

## Family 3. Dark-energy law rho_DE ~ adot^-1/2
Passes (beats Lambda, Delta chi2 -7). Consequences: fate (`future/`), z = 0.65 release. Signature (predictions/): phantom
crossing exactly at acceleration onset (z ~ 0.7), mimics (w0, wa) = (-0.90, -0.25) [corrected: first pass used beta=1], beats LCDM by dchi2 5.5-7.3; ties w0wa by
AIC, beats it by BIC. 21-cm step <= 0.7 mK (not near-term). Next decisive: binned w(z) crossing (DESI DR3/Euclid). Early electron with SPT-3G D1 added (SPA+DESI+DES):
m_e = 1.0099 +/- 0.0049 (prediction 0.4-1.1% survives, 2 sigma, not decisive). Hubble tension: not fixed by late physics.

## Family 4. The CMB needs a cold dark component; galaxies must not end up with it; clusters need some
The core open problem. Root cause found every time: the fluid is cold and clumpy early (CMB, Lyman-alpha), galaxies form early
and capture it, and lensing shows no halos at z 0.3-0.9.
- Keep it out by pressure or stiffness: mass term, Jeans window, density pressure, DBI phase change, viscoelastic: closed.
- Keep it out by a single switch (rate, speed, stress, mass, depth): closed (galaxies in the middle).
- Add it next to MOND (hybrid, salt rule): closed.
- Move it with currents or drag (gravity currents, frame-locked, partially locked): closed or costly (growth damping).
- Other matter (hot DM, missing baryons): closed.
- Heat it out (shaken ocean, isolated wells, dark fountain): closed (lensing vs redshift; Lyman-alpha vs escape).
- The fluid in a galaxy IS its MOND halo (one thing, not added), the original ocean picture: budget checks PASS
  (supply ample; total MOND halo mass of the universe = 0.3-1.5 x the CMB fluid for g_e = 0.01-0.05 a0). Khronon already has it
  (paper eqs 3.13/3.16: one conserved density = dust + phantom) and its dynamics give a stable saturation at exactly MOND.
  Problem: in the MOND regime the fluid has no self-gravity, so it gathers <~4 Mb, too little beyond ~4 r_M. Needs CDM-like
  self-gravity on >~ Mpc scales (crossover 1/mu). Earlier hybrid/DBI collapse runs double-counted (fluid + MOND). Crossover window (one-fluid): linear OK (Lya 0.995, sigma8
  unchanged); a crossover growing from 0.1 Mpc (z=3) to >= 1 Mpc today expels the excess at ~30 kpc (galaxy ~ MOND amount), but
  at 100-300 kpc the fluid is short of MOND; with realistic peak surroundings + external field (0.025-0.05 a0) the gap is
  ~1.2-2.5x (worst at ~100 kpc). 3-D run with the DBI fluid law (no hand-picked schedule): halos are dust-like (CDM) until
  z ~ 0.5-0.7 (DBI well-depth cap ~ a^6), confirmed; at z = 0 the CDM-built halo is 1.5-2.5x short of the isolated MOND
  equilibrium, between the external-field and isolated targets; late run (z 0.3 -> 0): once MOND switches on, the halo's random motions unbind it (fluid inside 300 kpc -> ~0.4 of
  the MOND need; external field no help). FAILS without dissipation. With dissipation of random motions (cooling time
  0.3 Gyr, picked) the fluid at 100-300 kpc settles to the MOND amount (+-6%); needs dissipation only in the MOND regime
  (not in the dust era), inner region over-collects. Grid channel searched: the gate is free (Xi coupling vanishes
  in the dust era), but khronon-wave radiation needs ~190 km/s waves, excluded by cosmic-ray Cherenkov limits. Open.
  High-z BTFR (KMOS3D, Sharma+24) mildly favours 'no MOND at z~1-2'. `khronon_dynamics/` sections 8-10

## Family 5. Black holes
Planck stars: consistent, no observable effect for >1e26 yr. Ended holes can't make voids or fix H0: closed.

## Family 6. Origin: Big Bang singularity vs grid bounce (bounce/)
Grid density cap -> bounce (LQC-like) instead of a singularity: consistent, not testable alone. Our DE law forbids turnaround,
so at most one bounce from an always-contracting branch.
Bounce INSTEAD of inflation (matter/LambdaCDM bounce, with Lambda or our DE law in the contracting branch): n_s = 0.965 forces a
running of +0.21 to +0.23, ~30 sigma from Planck. FAILS. Bounce + inflation: survives, but needs an inflaton (new ingredient).
Primordial black holes: not predicted either way (needs large early fluctuations; our early universe is the CMB-fitted one).
If Planck stars are real, primordial holes ending today weigh ~1e23 kg (asteroid mass), not ~1e11 kg (black_holes/).

## Family 7. Fluid in contact with visible matter (energy exchange; contact/)
Purpose: make halos track the baryons (the open R2/R3 issue without MOND). Literature: Famaey-Khoury-Penco 2018 (needs
sigma = C a0/(n_DM v^2)). Needs ~0.3-18 cm^2/g in galaxies; same law at recombination is 6-110x over Planck's DM-baryon bound
-> must switch on after recombination; strong coupling in the IGM at z = 3 and near-strong at z = 100 -> Lyman-alpha
temperature and 21-cm are the tests. NOT the same as Family 4's drag/currents (fluid moved by the grid) or the hot-halo
X-ray budget (that was heat dumped into halo gas).
CLOSED (early_tests.*): 21-cm fine for heavy DM, but Lyman-alpha gas locked to the fluid 25-43x too fast (no pressure smoothing),
CMB 6-110x, and in galaxies the contact drags disc gas to a stop in 0.3-0.55 Gyr. A momentum sink in the grid is worse.

## Gravity as backdraft / inflow (Coalesce, Oct 2026), brainstorm only, not tested
Three readings: (1) as a PICTURE of gravity: exact. GR's 'river model' (Painleve-Gullstrand; Hamilton & Lisle 2008) has space
flowing into a mass at v = sqrt(2GM/r); a horizon is where the inflow reaches c. Same content as GR, no new prediction.
(2) as a literal sink (a medium consumed by mass, like air into a vacuum cleaner): a conserved inflow gives v ~ 1/r^2 and the
wrong force law; Newton needs the flow to be non-conserved, so the medium must be destroyed along the way. Old aether-sink and
Le Sage 'pushing gravity' theories died on drag/heating, aberration (Laplace) and eclipse shielding limits.
(3) as a real flow with its own rest frame: a 'headwind' for moving bodies = preferred-frame effects, bounded by
alpha1 < ~1e-5, alpha2 < ~1e-9 (pulsars, solar spin). Khronon passes because its slicing does not flow at 1PN.
As a way to move the dark fluid: Family 4 (currents/infall), closed.

## Time as a stamp on every layer and cell (Coalesce, Oct 2026), brainstorm, consistent with the base
This is Khronon theory's own variable: a field tau(x) (the 'khronon') whose value is the time stamp; layers are the
surfaces of equal stamp. Two quantities must be kept apart: the STAMP (a global label, same step between layers
everywhere) and the TICK RATE (proper time per stamp step, the lapse N, slower near mass). Gravity = the tick rate varying
across a layer. Consequences: stamps only increase along any path a body can take (no time loops); a global stamp means a
hidden 'true simultaneity' that experiments must not detect: preferred-frame bounds alpha1 < ~1e-5, alpha2 < ~1e-9 and
gravitational-wave speed = c to 1e-15; Khronon passes these. Inside black holes khronon theories have a 'universal horizon'.
No new test beyond those; it would settle the OPEN 'time layer' meaning in favour of moments in time.

## Crunching the grid ahead of a ship (warp; Coalesce, Oct 2026), brainstorm only
= Alcubierre (1994) warp: contract space ahead, expand it behind. Needs negative energy (no known matter supplies it);
cost set by the grid's stiffness c^4/G ~ 1e44 N (rough: shortening a 1 km region by 10% ~ 1e45 J, several Jupiter masses
of energy, and of the wrong sign). Grid-specific twist: with global time stamps (Khronon foliation) faster-than-light
travel would not create time-travel paradoxes, since stamps still only increase. Density cap limits how far cells can be
crunched. Not testable; no claim.

## Light slower when the grid was less stretched (Coalesce, Oct 2026): TESTED, mild support
Grid speed limit c = cell/tick; early grid -> slower c -> larger alpha. SPA+DESI+DES: alpha_rec/alpha_0 = 1.0031 +/- 0.0013
(dchi2 -5.2). Overlaps the early-electron signal (both set atomic energies). Must have frozen by z ~ 4 (quasars, clocks).
`predictions/README.md` item 4.

## Hierarchy of forces; universe as one wave function (Page-Wootters) (Coalesce, Oct 2026), brainstorm
Hierarchy: gravity is weak because the grid is stiff (c^4/G); the real puzzle is why particles are so light vs the Planck
mass. Two-layer electron gives m ~ (1-M)^W: m_e/M_Planck = 4.2e-23 = 2^-74.3 -> ~74 layers at halving per layer
(Randall-Sundrum/domain-wall logic). Relocates the puzzle to a modest integer; not a derivation; untestable at the LHC.
Page-Wootters: the khronon stamp is a ready-made global clock, which removes the 'problem of time' gap; remaining gaps:
measurement/Born rule for one universe, initial state (past hypothesis), no complete quantum gravity, clock ambiguity.

## Chladni picture (Coalesce, Oct 2026): sand on a vibrating plate collects at the still lines (nodes)
Physics of the real effect: grains are kicked where the plate moves and come to rest where it doesn't, because every bounce
loses energy (inelastic). Without that energy loss there is no pattern. So it needs the same missing ingredient as the
dissipation requirement (khronon_dynamics section 9); it doesn't supply it. Fine powder goes the other way (to the moving
regions, carried by air currents).
Cosmic version: a standing vibration of the grid would gather matter on its nodes, i.e. a preferred spacing/lattice in
matter. Data: the CMB and galaxy surveys look like a Gaussian random field with one known preferred scale (BAO, already
explained by early-universe sound waves); old claims of 128 Mpc periodicity were not confirmed. So any such pattern must be
weak, or random-phase across many frequencies (which looks like ordinary initial fluctuations).
Checked (grid_patterns/): oscillation searches in BOSS + Planck limit any regular pattern to < 2-3% of the matter power on
2-22 Mpc/h scales (A_lin < 0.022-0.031, no detection).
Possible use: inside a galaxy, a vibrating grid plus a fluid that loses energy on each 'bounce' would settle fluid where the
grid is quiet. That is a candidate form for the dissipation channel, only if the energy loss itself is supplied.

## Where does the sloshing energy go? / never fall in fast (Coalesce, Oct 2026)
Budget: a Milky-Way halo's fluid sloshing energy ~ M sigma^2 ~ 1e12 Msun x (200 km/s)^2 = 8e52 J; released in 1 Gyr = 2.5e43 erg/s,
in 10 Gyr = 2.5e42 erg/s (comparable to or above the galaxy's whole starlight).
- As NEW free electrons: forbidden alone (charge conservation). As e+e- pairs: 1.5e49 pairs/s vs the Milky Way's 511 keV
  annihilation line ~5e43 /s, so 1e5-1e6 too many. As electron+proton (new hydrogen): 4.5e5 Msun per Gyr per galaxy (needs
  baryon creation; not excluded by this estimate alone, but a new law).
- As HEAT in existing free electrons (hot halo gas): the halo would shine in X-rays at 2.5e42-2.5e43 erg/s vs the observed
  Milky-Way hot-halo ~1e39-1e40 erg/s, i.e. 300-25000x too bright. Excluded.
-> the energy must stay dark (grid / dark sector), or there must be no sloshing to begin with.
Never fall in fast: the cleanest route (nothing to dissipate). Requires the MOND regime (fluid self-gravity off, gentle seepage)
to be on while galaxies assemble (z ~ 1-3). Two conflicts: Lyman-alpha (z 2-5) needs the fluid clumpy at ~1 Mpc, and with
the DBI law shallow structures switch first (wrong order). And gentle seepage alone gathers <~4 x baryons (1-D result), so
the outer halo needs supply from structure that clumped earlier. Checked (khronon_dynamics section 11): IMPOSSIBLE in Khronon-type theories. Both
handles (fluid law K(Q): deep wells look like an earlier universe; MOND function J(Y): low acceleration = calm) make the
diffuse forest calm before galaxies. A third handle (e.g. shell crossing) would still give an accretion shock at the calm
boundary. Only dissipation into a dark sink remains.

## Re-assessment without MOND (no_mond/README.md)
Rule: keep only data-required tests. Best fit without MOND: ocean = cold dark matter + grid DE law + grid picture. Salt and
'current' still fail without MOND; most fluid-steering ideas were moot (existed only to serve MOND). Requirement R1 (rotation
curves from visible matter): halos fit shapes (cored best, BIC), but zero-parameter MOND is 2.6x better than zero-parameter
abundance-matched halos. Must be earned by galaxy-formation physics. Next: R2 Tully-Fisher, R3 one acceleration scale.

## Quantum gravity: where the model's gaps are (Coalesce, Oct 2026), brainstorm + one test
The grid's gravity is CLASSICAL (Khronon metric theory; the tension-link field equation is its Newtonian limit). Gap map:
- HAVE (borrowed): a time variable (the stamp = Khronon foliation, fixes the problem of time); a UV cutoff (cell size
  l_P to 5.7e-28 m, GRB-tested); no singularity (density cap / LQC bounce); a fermion construction (two-layer electron).
- MISSING: (1) quantum rules for the grid itself (what is in superposition: cell shapes? link tensions?); (2) a spin-2
  graviton: scalar tension links give only spin-0; the metric is borrowed, not built from links; (3) Lorentz invariance
  beyond 1PN from a random lattice + stamp (bounds alpha1 < 1e-5, alpha2 < 1e-9, GW speed = c to 1e-15); (4) the
  cell-creation rule (space must add cells); (5) black-hole information; (6) the Bekenstein-Hawking 1/4 coefficient.
- TEST (quantum_gravity/area_law.py): quantised tension links on a random 3-D Mosaic (2744 cells). Entanglement entropy
  of a ball goes as R^2.00 and tracks cut WALL AREA best (R^2 0.991 vs volume 0.976): the area law holds on the grid.
  Coefficient 0.060 per cell-wall area vs the 0.25 per Planck area black holes need; cutoff- and species-dependent
  (Srednicki/Jacobson 'species problem'), so not a prediction. BORROWED result reproduced; gap (6) stays open.
- TEST gap (2), graviton (quantum_gravity/graviton_test.py, regge_gauge.py). Scalar links: helicity 0 only; node
  springs: 0, ±1; the graviton (±2) needs a tensor per cell = cell SHAPE = its link lengths. Derivative-based tensor on
  the random grid: FAILS (gauge residual 0.9, method artefact; cubic lattice exact). Link-length (Regge) action on the
  random grid: gauge symmetry EXACT (375/375 zero modes, residual 2.5e-13). So gravity on our grid must live in link
  LENGTHS (deficit angles), not tensions; E1 is its Newtonian shadow. 4-D graviton: Rocek-Williams 1981 (BORROWED).
  Quantum version = Causal Dynamical Triangulations (random simplices + time slicing = our stamp) / Horava gravity
  (IR limit = khronometric). BORROWED. Possible new question: does CDT/Horava give the Tension-Rate Law?

## Does CDT/Horava quantum gravity give the Tension-Rate Law? (Coalesce, Oct 2026): CALCULATED (quantum_gravity/law_from_grid.md)
- Action: a preferred-slicing minisuperspace term P = -(2/3) C (H a^s)^(-1/2) reproduces the law exactly (sympy, Noether
  identity holds); no extra degree of freedom (VCDM / extended-cuscuton class) so crossing w = -1 is ghost-free. But an
  analytic low-energy expansion in H can never give H^(-1/2): standard CDT/Horava EFT does NOT produce it. Needs a
  collective sqrt(N) effect + a physical link length.
- Counting audit: law needs INTENSIVE (vacuum-like) tension, and links that stretch (s = 1) rather than cells being added
  (s = 0 gives rho ∝ H^(-1/2)). Data fit of s (DESI DR2 + Planck priors + SN): s = 0.91-1.03 ± 0.15-0.20; s = 0 excluded
  at 5.0-6.7 sigma. [WITHDRAWN, see follow-up (7): the stretching length is comoving, not the cell.]
- Size of dark energy NOT explained (kick per crossing 6e-154 Planck densities). Law must be cut off near the Bounce.
- Independent check found 2 bugs (exact-q only valid at s=1; r_s integrated from grid point above z*): fixed, Claim 1
  moves <= 0.1 (-5.4 / -7.2 / -6.8). Open: VCDM perturbations instead of PPF in the CAMB fits (expected small).
- FOLLOW-UP (same day), quantum_gravity/law_from_grid.md sections 5-7:
  (5) joint beta-s fit: s robust at 0.72-1.06 for any beta; beta weakly fixed (Pantheon+/DES allow 1/2 at 68%/95%,
  Union3 prefers 1-3, Claim 1 point +6.6 there). 2-parameter family = w0wa fit quality.
  (6) PPF vs no dark-energy fluctuations (VCDM proxy): CMB cosmic-variance chi2 0.008 (TT), 0.03 (EE), sigma8 0.09%,
  lensing <= 0.28%: treatment irrelevant.
  (7) CORRECTION: Planck cells cannot stretch (G/c constancy: s_cell < 1e-3), so cells ARE added today. The counting length
  in Claim 1 must be a COMOVING length distinct from the cell (candidates: matter/Ocean separation, parent cells of the
  mosaic, comoving correlation length). Earlier line "cells are not being added today" is withdrawn.

## Grid toy, iterations 1-2 (Coalesce, Oct 2026): quantum_gravity/toy_grid/LESSONS.md
- It. 1 (memory): the grid tension may lag the stretch rate by its memory time 1/(kappa H). Data (DESI DR2 + Planck +
  3 SN sets) need memory <~ 1/2 Hubble time; 1 Hubble time barely beats Lambda, 2+ is worse. Signature: w = -1 crossing
  comes AFTER acceleration onset by an amount set by the memory (memory 1/4 -> z 0.49 vs q=0 at 0.68). Monte Carlo 5000
  domains vs equation agree 1-2%.
- It. 2 (quantum kicks): quantum VACUUM fluctuations give no random walk (log only -> Lambda-like). REAL thermal quanta of
  a CONFORMAL field (CMB photons) give Var = Theta_c/(4 pi kappa adot) ∝ 1/adot: Claim 1's counting derived, no comoving
  length needed (resolves law_from_grid section 7). Not valid for gravitons. Independent check PASS with caveats.
  Next: coupling of grid tension to photons vs existing limits; what sets the memory.
- It. 3 (who jostles): CMB photons CANNOT (gauge invariance: ∫E dt is a boundary term, variance saturates; energy-density
  coupling gives s = 5, excluded). Needed: a massless conformally coupled SCALAR relic ('grid radiation', the links' own
  quanta). Prediction: Delta N_eff ≈ 0.027-0.057 (decoupled above QCD; T today ~0.9 K); below-QCD decoupling (0.30) is
  excluded by N_eff = 2.990 ± 0.070 (dN < 0.107). Testable by SO / CMB-S4-class. New requirement: negligible coupling
  to ordinary matter (fifth force).
- It. 4: memory DERIVED: tension = velocity of a minimally coupled grid field -> Hubble friction 3H (kappa = 3; conformal
  would give ~0.9, disfavoured). Zero-parameter fits (kappa = 3): quadratic energy -7.1 / -9.2 / -8.5 vs Lambda
  (Claim 1 -5.4/-7.2/-6.8; w0wa -7.1/-10.3/-13.2); crossing z 0.46, w0 -0.90. Look-elsewhere: 4 discrete variants tried.
  Relic must be SELF-thermalised (decay-made relic gives no walk). Iteration-3 Delta N_eff 0.027-0.057 WEAKENED to
  0 < dN < 0.107 (inflation + reheating set its temperature; Higgs-portal contact impossible with m_s < 1e-32 eV).
  No tree-level fifth force with s -> -s symmetry. Naturalness of m_s open (as for quintessence).

## Where next after toy iterations 1-4 (Coalesce, Oct 2026), brainstorm
Open issues in plain terms:
(1) HEIGHT: we explain the shape of the dark-energy curve, not its height. The coupling would need to be ~1e-150.
(2) TWO INGREDIENTS: the grid field must be 'ordinary' (minimal) and the jostler 'light-like' (conformal), chosen to work.
(3) FEATHERWEIGHT: the jostler must be lighter than 1e-32 eV, with nothing protecting it.
(4) DATA: Claim 1 ~2.5 sigma, Claim 2 ~2 sigma; galaxy regularity (R2/R3) still open.
Ideas:
 a. ONE FIELD (Occam): can the grid field's own thermal quanta jostle its own long-wavelength motion via self-interaction?
    If yes, (2) disappears. Testable in the toy (next iteration).
 b. Height from counting cells (an amplitude ∝ 1/sqrt(number of cells in the horizon), Sorkin-like) - CAUTION numerology
    risk; only pursue if it comes out of the toy's own equations, not by matching numbers.
 c. Featherweight from a shift symmetry of the grid field (a field that only appears through differences is massless).
    But conformal coupling breaks shift symmetry: tension with (a). Check.
 d. Decisive data: DESI DR3 binned w(z): the toy's crossing at z ~ 0.46 vs Claim 1's at 0.68 vs Lambda (none).
    Simons Observatory: N_eff > 0 and the early-electron shift (Claim 2).
- It. 5 (Coalesce: 'do the vibrations tell the height?'): height NO (coupling and relic temperature free). But the
  vibrations make dark energy LUMPY with a coupling-free ratio: correlation length ~ Hubble/3, delta rho/rho ~ 1.4 ->
  large-angle CMB imprint ~0.16 vs 1e-5 observed (~2e4 too strong, order-of-magnitude estimate). The patch-by-patch toy
  fails as built; Claim 1 itself (global law) unaffected. Escapes: (a) ~1e9 independent components, (b) global
  response only (VCDM-like), (c) noise not dominated by long waves.
- It. 6 (Coalesce: 'each layer has its own jostle; stacked they give a harmonious wave'; (a) segues to (b)): CONFIRMED as
  the only surviving microscopic picture. Lumpiness of N stacked layers sqrt(2(1/N + c^2)); CMB needs N >~ 3e10
  independent layers with layer-to-layer jostle correlation c <~ 6e-6; 74 layers far too few. 'Harmonious' = averaging,
  not synchronising (locked layers bring lumps back). Each layer needs its own relic jostlers (allowed if T_s <~ 4 mK
  at N = 1e10). Escape (c) short-wave jostling CLOSED: the 1/adot law needs horizon-scale noise. Open: what are the
  ~3e10 layers?

## What are the ~3e10 independent layers? (Coalesce, Oct 2026), brainstorm
Requirements (iteration 6): N >~ 3e10 nearly independent copies of the tension field (jostle correlation < 6e-6), each
with its own cold relic jostlers; gravity and matter see their SUM.
Candidates:
 1. SPECIES (favoured): N internal copies of the tension field per cell ('layers' = species, not places). Dvali's species
    bound says gravity's true cutoff is M_P/sqrt(N), so the effective cell size is sqrt(N) l_P. With the GRB cell bound
    (5.7e-28 m) this gives N <~ 1.2e15. Window: 3e10 <~ N <~ 1e15, i.e. cell 2.6e-30 to 5.7e-28 m, gravity cutoff
    7.6e13 to 3.5e11 GeV. Bonus (BORROWED, Dvali): many species is one explanation of why gravity is weak. Prior art:
    Dvali species bound; N-naturalness (Arkani-Hamed et al. 2016: N copies, each colder, Delta N_eff signature).
 2. HIDDEN-DIRECTION STACK: N nearly decoupled sheets along a 4th spatial direction (deconstruction / many-brane). Needs
    inter-sheet coupling tiny (fits c < 6e-6) so their modes stay nearly massless; KK modes of a smooth extra
    dimension do NOT work (massive). Equivalent to 1 seen from inside.
 3. NOT: time layers (already the memory), spatial patches (correlated over horizon/3), the 74 hierarchy layers (too few
    unless each holds ~4e8 species).
Tests: lower edge from large-angle CMB (residual dark-energy lumps ∝ 1/sqrt(N): a predicted ISW-like contribution just
below current level if N is near 3e10); upper edge from Lorentz-violation timing (LHAASO/CTA: the cell bound tightening
toward 2.6e-30 m would squeeze the window shut); Delta N_eff > 0 (small).
- It. 7 (Coalesce: gaps between layers limit interference to neighbours): RESCUES the stack. Correlation that falls off
  across the stack only costs a factor (1 + 2 sum c_k^2): leakage 0.9 per gap -> 2.5e11 layers needed (still inside the
  species window <~1e15). The real requirement is NO jostle common to all layers (1% common part -> lumps 1.4e-2,
  excluded). Picture: cold Ocean in the gaps does not carry fast jostles.
- It. 8: proper large-angle CMB (late ISW, l = 2-30) bound on the layer stack: N_eff >= 1.7e9 - 4.8e9 (2 sigma; two
  super-horizon treatments). Window 2e9-5e9 <~ N <~ 1.2e15 OPEN. Lump signature concentrated at l = 2-3 (steep fall);
  the real quadrupole is low, so no hint. Not yet included: matter response, lensing / galaxy clustering (may tighten).
- It. 9 + CORRECTION: iteration 8 had a time-weighting bug (sqrt(dt) for dt) overstating the bound ~100x; found by
  independent code, machinery validated on LCDM late ISW (D_2 = 74 muK^2). Corrected CMB bound N_eff >= 1.1e7 - 3.2e7
  (incl. matter response, +10%). Window ~1e7 <~ N <~ 1.2e15. Galaxy clustering: induced power <= 7e-3 of LCDM at the
  largest scales: no tightening.

## Coalesce's answers (Oct 2026): (1) each layer vibrates on its own, vibration set at the Big Bang; (2) a layer is pinned
## (pulled from many directions) but free in some
(1) Self-vibrating layers, started hot: matches iteration 4's requirement (made at the hot start after inflation, then
    self-thermalised). One ingredient instead of two: the tension (stretch) of a layer is jostled by the same layer's own
    vibrations. Scaling check (Langevin + fluctuation-dissipation): if the layer's own vibrations damp the tension at a
    rate Gamma ∝ T^n, the tension variance ∝ Gamma T/H ∝ T^(1+n)/H -> link-stretch exponent s = 1 + n.
    Data (stretch_scan): s = 1 fits; s = 2 (n = 1: a scale-free self-interaction, Gamma ∝ T) costs +57/+53/+27 vs Lambda,
    EXCLUDED; s = 0 (n = -1) +37/+30/+23, EXCLUDED. So the coupling between a layer's stretch and its own vibrations must
    be 'Ohmic' (damping independent of temperature), like the linear coupling of iteration 2, and weak (Gamma << H;
    otherwise the tension simply reaches equipartition and loses the 1/H). A Kirchhoff-type coupling (tension ∝ wobble
    gradient squared, as in a drum skin) gives s = 5: EXCLUDED.
(2) Pinned but free in some directions = massless wobbles along the free directions (protected by that freedom), massive
    along pinned ones. Insight: the stretch must couple LINEARLY to a free-direction wobble, which slightly breaks the
    freedom and gives the wobble a small mass. That breaking is controlled by the same tiny coupling that sets the
    (small) height of dark energy: as the coupling -> 0 the freedom is restored ('technically natural'). Next calculation:
    is the coupling required for the observed height small enough to keep the wobble lighter than ~1e-32 eV?
- It. 10 (naturalness of Coalesce's pinned-but-free wobble): FAILS in the minimal model. Linear link L = g Phi h (the only
  direct push) + canonical tension energy: height needs g >= 3.5e-25 eV^2 (best case N = 1.2e15) but stability/lightness
  need g <= (3H0)^2 = 1.9e-65 eV^2: 1e40x conflict. Pinned wobble, derivative coupling, potential energy, stiffness
  rescaling all fail too. The jostling picture explains the SHAPE (1/adot, memory, smoothing) not the SIZE. Claim 1
  unaffected. Open: nonlinear non-mixing link; noise via gravity / time stamp.

## Coalesce (Oct 2026): drop the 'non-simple link' (agreed: it would need its own explanation). New idea: the jostling
## comes from FREE ELECTRONS repelling each other near the layers, generating waves/vibrations. Checked (no new code):
- Scaling: free electrons thin out with expansion, n_e ∝ a^-3. Shot/collision kick rates ∝ n_e v (IGM temperature roughly
  constant after reionization; Coulomb rate ∝ n_e T^-3/2; Thomson ∝ n_e): all give link-stretch exponent s ≈ 3. Data:
  s = 0.72-1.06; s = 2.5 already costs +77 to +139 vs Lambda (stretch_scan). EXCLUDED.
- Electrons repel through electric fields = photons; iteration 3: EM fields cannot random-walk the tension (gauge: ∫E dt
  is a boundary term). Only density-type couplings remain, which give the a^-3 scaling above.
- Ionisation history: free-electron fraction drops ~5000x at recombination (z 1100) and returns at reionisation (z ~7):
  the jostling would switch off and on, with a jump in dark energy at z ~7.
- A light field coupled to electrons -> fifth force on electrons; equivalence-principle tests are extremely tight.
- Positive link kept: Claim 2 already ties electrons to the grid tension, as a ONE-TIME energy transfer (z ~100-200),
  not ongoing jostling.

## Coalesce (Oct 2026, 'way out there'): an atom type that constantly collects and releases free electrons. Checked:
- GOOD part: catch-and-release events are discrete and independent = shot noise, exactly the sqrt(N) counting Claim 1
  needs.
- Problem: the rate. Events per volume = (number of atoms per volume) x (cycles per atom). Atoms thin out as a^-3
  (s ≈ 3, excluded). Real case: intergalactic hydrogen is constantly photo-ionised and recombines; cycling per volume
  = recombination rate ∝ n_e n_p ∝ a^-6 (s ≈ 6, excluded). Dark atoms (atomic dark matter, Kaplan et al. 2010;
  Cyr-Racine & Sigurdson 2013) thin out the same way. Plus: electrons push through photons (iteration 3) and matter
  coupling -> fifth force.
- Insight: the data need events per volume ∝ 1/a. Only two kinds of source thin out that slowly: (i) the temperature of
  a relic glow (iteration 2), (ii) something living on SHEETS that are not added as space grows (area per volume ∝ 1/a;
  a frozen domain-wall network behaves this way). If the catch-and-release happens ON comoving sheets, the rate is
  right. Seed: are those sheets the grid's own walls? (Constraint to check: frozen walls must be light enough not to
  dominate, the Zel'dovich bound.)

## Coalesce (Oct 2026): stretching cools, like a forged bar drawn out from end to end: more surface, so the void cools it
## faster. Applied to the relic glow (#1), combined with the sheets (#2):
- Unification: if the glow is each layer's OWN vibration (#1), and the layer is a sheet that stretches without
  multiplying (#2), stretching cools the vibrations as T ∝ 1/a (wavelengths stretched) -> exactly the rate the data need
  (s = 1). The 'cooling glow' and 'non-multiplying sheets' are the same object: vibrations of stretching sheets.
- Forged-bar test (EXTRA cooling by leaking heat into the void/gaps): T ∝ a^-(1+eps) gives stretch exponent s = 1 + eps.
  Data (joint beta-s scan): s = 0.72-1.06 (68%), best 0.82-0.86 -> eps <~ +0.06 (68%), <~ +0.2 (95%); leak rate
  <~ 0.2 H. If anything the best fit has the glow cooling slightly SLOWER than 1/a (heat flowing in, not out), but
  s = 1 (no leak) is fully consistent.
- Where leaked heat would go: the gaps (the Ocean). The glow's energy is tiny (Delta N_eff < 0.1, ~1e-5 of matter), so
  warming of dark matter is negligible: no conflict with cold dark matter.
- It. 11 (Coalesce: jostling via gravity, rubber sheet pulled in all directions): no free coupling (G known), so
  predictive: Phi per layer 1e-53 to 1e-59 -> predicted dark energy 1e-99 to 1e-102 of observed. Gravity route closed
  for the SIZE. Conclusion after it. 10-11: jostling explains shape/memory/smoothness, not size. Structure: large
  baseline tension (size unexplained, like Lambda) MODULATED by jostling.

## Coalesce (Oct 2026): ponder the bounce ('our universe the result of a bounce back') in light of toy iterations 1-11
Known from before: the density cap gives a bounce (LQC, borrowed); a bounce ALONE fails (~30 sigma, needs inflation);
bounce + inflation is allowed.
1. The bounce as the 'tuning' of the baseline tension (the SIZE problem). Vacuum-like tension is NOT diluted by inflation
   (relics are), so a baseline set at or before the bounce survives to today. Prior art addressing size this way:
   Steinhardt & Turok 2006 (Science 312, 1180): in a cyclic universe the cosmological constant relaxes a little each
   cycle, so most cycles have a tiny positive value; also 'relaxing the cosmological constant' (JHEP12(2016)022).
   Tension with our law: with Claim 1 the far future is a ∝ t^5 (no recollapse), so OUR expansion never turns around;
   the bounce would be a one-time past event (or our cycle the last), not an endless cycle. A ratchet over cycles would
   need the law to change in late times. OPEN.
2. The law at the bounce: rho ∝ |adot|^-1/2 spikes where adot = 0. The bounce is a natural RESET moment for the tension
   (the counting breaks down there anyway) - a place where the baseline could be set.
3. The layers' vibrations (Coalesce #1, 'started at the Big Bang'): in a bounce picture, the hot start IS the bounce
   (compression heats); the glow is then rebuilt at reheating after inflation (iteration 4).
4. A testable overlap: LQC bounce + inflation predicts SUPPRESSED power at the largest angles (Ashtekar, Agullo et al.;
   linked to the low CMB quadrupole and power asymmetry). Our layer lumps ADD power at l = 2-3. Both act on the same
   multipoles: a combined fit could constrain bounce and layer count together. Caution: two effects tuned to cancel
   would be a fudge; only a joint, parameter-counted fit is meaningful.
- Its. 12-15 (bounce/baseline/future/self-tuning, cross-applied): real Planck low-l likelihood: bounce suppression
  only dchi2 -1.4 (not evidence); layer bound N_eff >= 2.9e7 (matches it. 9). Jostled fraction f: data want f >= 1,
  mildly f > 1 (negative baseline) -> 'large positive baseline' (it. 11) disfavoured. Negative baseline never
  recollapses: jostled energy ∝ 1/H self-tunes it away -> coasting future, bounce must be one-time (no cycle). Self-
  tuning + stability bound: H would be >= 1e26x too large -> size problem moved, not solved.

## DROPPED for now (Coalesce, Oct 2026): the bounce. Reason: no improvement (real Planck low-l: dchi2 -1.4, AIC +0.6;
## one-time only in the toy). Can be revived if a later result needs it.

## Penrose: gravitational entropy and the Weyl curvature hypothesis (WCH) (Coalesce, Oct 2026), discussion seeds
WCH: the universe began with zero Weyl (tidal) curvature = perfectly smooth = minimal GRAVITATIONAL entropy; clumping
under gravity raises gravitational entropy (black holes maximal) and gives the arrow of time. Seeds for the grid:
 1. Grid reading of Weyl: Ricci = how much cells are squeezed overall (matter); Weyl = how cells are DISTORTED in shape
    (stretched one way, squeezed another) = deficit-angle pattern beyond uniform squeezing (Regge picture,
    quantum_gravity/regge_gauge.py). WCH = 'the mosaic started with no shape distortion'. Gravitational entropy ~
    variety of cell-shape distortions.
 2. Arrow of time from cell creation: cells are ADDED as space grows (constants test, law_from_grid sect. 7); the number of
    grid configurations grows -> entropy capacity grows in the direction cells are added. 'Time runs forward because the
    grid grows.' The time stamp (Khronon) gives a preferred slicing but no direction; WCH + cell creation supply it.
 3. Our jostling is DISSIPATIVE only in expansion: Hubble friction (-3H) damps the tension's motion -> irreversible ->
    arrow aligned with expansion. In contraction the same term AMPLIFIES (anti-friction): the dark-energy mechanism is
    intrinsically time-asymmetric. (Consistent with dropping the bounce.)
 4. Testable coincidence to check (not assume): gravitational clumping (Weyl growth) slows when acceleration starts.
    Claim 1 crosses w = -1 at q = 0 (z 0.68), the toy at z 0.46. Compute the history of gravitational-entropy production
    (linear growth + halo formation, e.g. Clifton-Ellis-Tavakol 2013 gravitational-entropy measure) and see where it
    peaks/turns. If dark energy's turnover tracks gravitational-entropy production, that is a physical link (caution:
    must be computed, not matched).
 5. Penrose's conformal cyclic cosmology (CCC) is cyclic -> set aside with the bounce.
- Its. 16-19 (Penrose/WCH, quantum_gravity/arrow_of_time/README.md): (16) gravitational-entropy production peaks scatter
  z ~ 0-1.4; horizon-entropy match is circular -> NO link to dark energy's turnover (idea dropped). (17) random mosaic
  irregularity averages away (not Weyl) -> compatible with smooth start; rebuilt cells erase shape distortion -> Weyl and
  gravitational entropy live in LINK LENGTHS (consistent with Regge gauge result). (18) generalised second law holds for
  Claim 1 and the toy; unlike LCDM (finite de Sitter ceiling) our horizon entropy grows forever. (19) in contraction the
  tension grows as a^-6 (stiff, same as shear): mechanism intrinsically time-asymmetric; Penrose's Bang/Crunch asymmetry
  built in; supports dropping the bounce.

## Coalesce (Oct 2026): a smooth start implies the grid EXISTED (smooth) before the Big Bang; the 'Big Bang' is when
## distortion of the grid started.
- Agrees with a real open problem: the smooth (low-entropy) start must be explained or assumed (the 'past hypothesis';
  Penrose's objection that inflation itself needs special initial conditions).
- Combined with iteration 19: the smooth state CANNOT have come from a collapse (contraction makes the tension and the
  tidal chaos grow as a^-6). So if the grid existed before, it was QUIET/STATIC, not contracting. Consistent with
  dropping the bounce.
- Prior art matching this picture: (1) 'Emergent universe' (Ellis & Maartens 2004): the universe sits in a static state
  in the infinite past, then starts expanding (and inflates); no singularity, no bounce. (2) 'Quantum graphity' /
  geometrogenesis (Konopka, Markopoulou & Smolin 2006): space is a network that is disordered when hot and condenses
  into a smooth, regular geometric phase as it cools; the 'Big Bang' is that phase transition. Both are BORROWED
  frameworks close to 'a smooth grid existed, then began to stretch and distort'.
- In our model: the time stamp can exist in the quiet phase (labels with nothing changing); the arrow of time starts
  when stretching and distortion start (iterations 17-19).
- Wording: 'Big Bang' (Hoyle's joke name) is not an explosion from a point but expansion everywhere; 'the moment the
  grid started stretching' is a fair restatement.
- Tests to consider: emergent/static-phase models leave a largest-scale imprint (power suppression, like a bounce;
  iteration 12 found no preference, dchi2 -1.4); the static phase must be STABLE (the classical Einstein static universe
  is not; some quantum-gravity versions are). Candidate calculation: is a static stretched grid stable in our toy (does
  the jostled tension destabilise it, given it grows when H -> 0, iteration 14)?
- It. 20 (Coalesce's quiet pre-existing grid): (A) CORRECTION: the toy's tension motion energy is a stiff fluid fed by the
  glow (decelerating, energy-limited to < 1.3e-6 of critical) -> the dark-energy fits are valid only in the VCDM reading
  (jostling sets the SHAPE of a vacuum-like tension, energy via the gravity sector, SIZE free) - explains its. 10/11/13 in
  one line. (B) a quiet grid cannot stay quiet: no expansion = no friction = unbounded tension build-up -> self-starting
  Big Bang; direction not chosen by the toy; expanding branch smooth, contracting branch chaotic (it. 19). (C) large-angle
  imprint allowed, not favoured (it. 12).

## Self-audit (Coalesce, Oct 2026: 'if all iterations answer correctly, isn't that an issue?')
Honest tally of the toy/quantum-grid work (iterations 1-20 + side checks):
FAILED (idea dropped or picture broke): photons as jostlers (it. 3); single-layer lumps 2e4x too strong (it. 5);
  short-wave jostling (it. 6); height/featherweight naturalness 1e40x (it. 10); gravity-mediated jostling 1e100x
  (it. 11); free electrons (s ~ 3); catch-and-release atoms (s ~ 3-6); self-tuning vs stability (it. 15); entropy-timing
  link (it. 16); bounce not favoured (it. 12) and no cycle (it. 14); literal (stiff) reading of the toy (it. 20).
RESCUED by adding or re-reading something (ACCOMMODATIONS, not successes): lumps -> many layers (N >= 3e7) + gaps;
  'jostlers' -> a new dark scalar; size -> declared a free normalisation; toy energy -> VCDM reading (it. 20);
  conformal vs minimal coupling chosen to work.
GENUINE RISKY PASSES (could have failed, did not): Claim 1 beats Lambda with zero parameters (3 SN sets); data measure
  s ≈ 1 (could have been 0 or 3); memory kappa = 3 DERIVED from Hubble friction and inside the data window; layer bound
  reproduced by two independent methods (3.2e7 vs 2.9e7); second law (weak test: nearly guaranteed).
Lesson: the microscopic toy has become flexible (ingredients added after failures = epicycle risk). Its explanatory
  value now rests on a few risky predictions only:
  (P1) w = -1 crossing redshift: 0.68 (Claim 1) or 0.46 (memory kappa = 3), vs never (Lambda), DESI DR3 / Euclid;
  (P2) Claim 2 early-electron shift (Simons Observatory, SPT-3G full);
  (P3) Delta N_eff > 0 (weak); (P4) coasting future (mild; f > 1).
Rules adopted from now: (a) every new ingredient must come with a NEW prediction or be marked 'accommodation';
  (b) predictions written down BEFORE new data (pre-registration file); (c) keep counting free choices.

## PRE-REGISTRATION frozen 2026-10-03 18:19 PDT, commit cb5154f: predictions/preregistration/ (PREREGISTRATION.md,
## predictions.json, prediction_wz.png). P1 crossing z 0.68 (Claim 1) / 0.46 (memory kappa = 3) with binned w and kill
## criteria; P2 m_e(rec)/m_e0 = 1.004-1.011; P3 0 < dN_eff < 0.107 (weak); P4 consequences. No re-tuning after new data.

## Back to the stuck point: the SIZE of dark energy - intuitive candidate (Oct 2026), brainstorm + magnitude check
'Votes that nearly cancel': every grid cell in our causal past contributes a random +/- to the grid tension; the net is
the leftover imbalance, ~ 1/sqrt(number of cells). Planck 4-cells in one Hubble 4-volume: 5.2e243 -> 1/sqrt = 1.4e-122
(Planck units); observed rho_DE = 1.1e-123: within a factor ~12 (votes over one Hubble time) or ~110 (votes within the
toy's memory, 1/3 Hubble time) - versus the usual 120 orders of magnitude. This is Sorkin's 'everpresent Lambda'
(causal sets), which PREDICTED Lambda ~ 1e-120 before its 1998 discovery: BORROWED, but the grid gives it a home
(cells exist and are added; Coalesce's 'averaging, not marching in step', it. 6-7).
Also explains 'why now' (dark energy ~ critical density at every epoch) and allows a NEGATIVE value (random sign;
cf. it. 13's mild preference for f > 1).
Problems to test before believing: (1) the simplest everpresent-Lambda history fluctuates and tracks H^2 and was in
tension with data (earlier test; literature); (2) its time dependence (variance ∝ H^2) differs from our law's shape
(∝ (aH)^-1/2 or 1/(aH)); a combined model must fit DESI+SN+CMB; (3) the factor 12-110 must come out, not be tuned.
- Terminology: 'votes' -> RANDOM NUDGES (fluctuations); no choice or intelligence implied (Coalesce, Oct 2026).
- Coalesce: the binary nudge could be SPIN (two-valued, known physics, no new bias). Check: electron spins are too few:
  ~1e80 electrons -> leftover 1/sqrt = 1e-40 (photons ~1e89 -> 1e-45), not the ~1e-122 needed; electrons also dilute as
  a^-3 (s ~ 3, excluded) and spin-gravity couplings are tightly tested. Refined version that keeps the idea: give every
  grid LINK/CELL its own two-valued spin-like state. That is exactly loop quantum gravity's spin networks (links carry
  spin labels; areas come in units set by them): BORROWED. Count = Planck cells (~1e244) -> the right size. Bonus to
  explore: the electron is a pattern on the grid (two-layer electron), so its spin may be the grid's own spin
  showing through. OPEN.
- It. 21 (spin-flip size + memory, quantum_gravity/size/README.md): SIZE right within ~100x (N = 6e241 remembered flips ->
  75x critical vs 0.69x). HISTORY FAILS: a size recomputed from the remembered horizon tracks the critical density
  (Omega_DE = const x random); CMB (<~0.02 at recombination) + BBN (<~0.1) vs 0.69 today: 0 of 20000 histories pass.
  Lesson: size and shape are linked; the size must be accumulated/frozen, not recomputed each moment. Candidates: frozen
  at launch of the quiet grid (needs ~1e244 cells then; loses 'why now'), or a ratchet of flips that are never undone.

## Coalesce (Oct 2026): stretchable things already have built-in tension (rubber wants to go back when pulled)
- Matches established physics: dark energy IS a tension. In gravity, tension = NEGATIVE pressure, and negative pressure
  makes expansion SPEED UP (pressure gravitates; for w = -1 the tension equals the energy density). The rubber
  'wanting to go back' locally and the universe accelerating are the same property seen two ways.
- Built-in = a MATERIAL property, set when the material formed (rubber's chemistry fixes its elasticity). This is the
  'frozen' option that iteration 21 said is needed: the size should not be recomputed from the horizon each moment.
- Grid version of rubber: as space stretches, the grid adds cells (new material) to relieve the strain. Dark energy =
  the RESIDUAL strain left because relief lags behind stretching (stick-slip: a cell is added when local strain reaches a
  threshold eps_c). Two cases to compute:
   (a) relief tied to the Planck tick: residual strain ~ H t_P -> rho ~ rho_P (H t_P)^2 ~ H^2 M_P^2: right size but
       TRACKS the critical density -> same failure as it. 21 (generic for any size tied to H).
   (b) relief at a fixed material yield threshold eps_c: residual strain cycles 0..eps_c -> rho ~ stiffness eps_c^2/3,
       CONSTANT in time (frozen, like rubber's yield point), shape from the jostling. Size needs eps_c ~ 3e-62: the open
       question becomes 'why is the grid's yield threshold so small' - must be derived, not set.
- It. 22 (Coalesce's built-in tension, stick-slip): prompt relief -> leftover strain CONSTANT (frozen size, behaves as
  Lambda); short relief delay -> w > -1 always (no crossing); long delay -> runaway. Size needs eps_c = 8e-62 = one cell of
  stretch per row of ~1.2e61 cells = 1.4x today's Hubble length: either tracks the horizon (it. 21 failure) or matches today
  by coincidence. Data: = Lambda (loses Claim 1's gain); as positive baseline disfavoured (it. 13). Pattern across 21-22:
  natural size mechanisms either track the horizon or need a 'why now' coincidence.

## Coalesce (Oct 2026): it is common sense that the size is tied to our horizon - we cannot see past it in any direction.
- Agreed in substance: everything we can measure lies inside our horizon, so a dark-energy size set by the horizon is
  natural. Correction of picture: the Big Bang has no location (it happened everywhere); our horizon is a sphere around
  US, set by how far light has travelled.
- Prior art taking exactly this view: holographic dark energy (Cohen, Kaplan & Nelson 1999: vacuum energy limited by the
  horizon size, rho <~ M_P^2/L^2 -> right size). Using the PAST/Hubble horizon fails (it tracks matter, iteration 21's
  failure); Li 2004 uses the FUTURE event horizon (how far we will EVER see): accelerates, w ≈ -1, and can cross -1 -
  but for c < 1 it crosses from w > -1 (past) to w < -1 (future): the OPPOSITE order to Claim 1 and to DESI's
  preference. Test to run: fit Li's model (1 parameter c) to the same data and compare with Claim 1.
- Coalesce's correction (kept in mind, parked): 'no location for the Big Bang' holds INSIDE our horizon (CMB looks the
  same in every direction to 1e-5: no centre visible). Beyond the horizon we cannot know: a larger structure with a
  'birthplace' is not excluded (e.g. bubble universes in eternal inflation, where each bubble has a centre in the larger
  space). Possible test if revived: a large-scale dipole or gradient at the edge of what we see (CMB large-angle
  anomalies) could hint at it.
- It. 23 (horizon-tied size: Li 2004 holographic DE, future event horizon, 1 parameter c): Delta chi2 vs Lambda +44.5 /
  +45.5 / +41.5 (Claim 1: -5.4 / -7.2 / -6.8). Best c ~0.7 -> w0 ≈ -1.10 (phantom NOW, crossing the wrong way); BAO, SN
  and CMB all object. Horizon-based size: right magnitude, holographic SHAPE strongly excluded; supports Claim 1's
  crossing order. (First run had a z <= 30 truncation bug; fixed, no material change.)

## Trampoline: Pools (halos) sag the sheets and add tension (Synthesis + Coalesce, Oct 2026) -- CLOSED for the size/history
Motivated by the sky checklist (`quantum_gravity/size/ocean_sky_checklist.md`): DM is constant to a few % since the CMB, so DE
cannot be drained from it; only its arrangement can matter. Pre-registered (commit 2abb7e2), then fitted: tension ~ pooled
fraction gives Delta chi^2 +32 to +50; tension ~ sag energy +282 to +596. Bare size 4.6e-7 of the need. The local (galaxy)
version is Family 1 (static links -> Newton). Lesson: the data read the expansion clock (peak at q = 0), not the structure
clock. Do not re-propose clumping-driven dark energy without a reason it would peak at the onset of acceleration.

## Sheet <-> gap crossing sets the dark/ordinary ratio (Coalesce question, Oct 2026) -- OPEN, borrowed (asymmetric DM)
Shared leftover charge until crossing shut at T_f > ~7 GeV -> Ocean particle ~8.5-13 GeV (simplest content); no annihilation
signal; nucleon cross-section <~1e-49 cm^2 (below the neutrino fog). Pre-registered at bda169c; consistent with LZ/XENONnT nulls
(weak test). Trades 5.36 for a mass; would become an explanation only if the grid fixes m ~ 10 m_p. `ocean_origin/`

## Anglerfish: the Ocean grows heavy by eating free electrons (Coalesce, Oct 2026) -- CLOSED (budget)
All electrons weigh 4.8e-4 of ordinary matter; the Ocean is 5.36x ordinary matter -> eating every electron supplies 1/11,000
of its mass. Also the sky: electrons are not missing (CMB recombination, charge neutrality), and Bullet-Cluster gas (full of
free electrons) is not touched by dark matter. The KEPT kernel: 'heavier because built from the same kind of pieces, bundled'.
Literature version: twin (mirror) sector -- a copy of the strong force in the gaps makes twin baryons ~5 Lambda'_QCD, mass
2.5-100 GeV, ratio ~5 without tuning the mass to the proton (Garcia Garcia, Lasenby & March-Russell, PRL 115, 121801, 2015;
Farina 1506.03520). It predicts dark radiation Delta N_eff ~0.075-0.16 (our P3 window: < 0.107). NEXT: test 'gaps hold a twin
copy' against the checklist and Delta N_eff before adopting (it is a new ingredient; must bring predictions).
  Iteration 26 result (ocean_origin/README.md): twin neutrino-only passes Delta N_eff (0.06-0.07 < 0.107); twin photon fails
  (0.13-0.16); self-collisions pass; weight consistency FAILS by 1.3-2.4x in the crude sharing (needs m_b' 8.6-9.5 vs 12.5-21 GeV).
  Parked, not adopted. Re-test only with the full sharing (charge neutrality + sphalerons) and the same pre-set window.
  Iteration 27 (full sharing: neutrality, lepton number, masses): needs m_b' 7.7-9.8 GeV, never in the pre-set 12.5-21 window.
  Fraternal twin Ocean CLOSED in this form. Do not re-propose without a new reason for lighter twin quarks plus a new prediction.

## The book: time has a fixed total of pages x; 'page n of x' (Coalesce, Oct 2026) -- OPEN (borrowed: vacuum-energy sequestering)
Size from the TOTAL length (fixed fee, not recomputed): rho_DE ~ rho_P/x^2 needs x ~ 3e61 Planck ticks = 52 Gyr total, 3.7x
today's age (factor ~1-12x for an O(1) constant). 'Why now' becomes 'a random page of a finite book'. Kaloper & Padilla 2014:
finite total lifetime required (recollapse). Conflicts with pre-registered P4 (coasting future): adopting it = new model.
Sheets -> book length (iteration 28, book/): sheets = pages fails by >40 orders; sheets setting the tick (species bound) makes
the book end 800x-1e7x too soon. Sheets are side by side, not pages; x is a separate number. NEXT: test the recollapse
version's w(z) today (pre-register before fitting).
  Iteration 29 (book/iter29_can_the_book_close.py): Claim 1 + any negative constant has exactly one positive H at every a
  (analytic + numeric): no turnaround, coasting forever (same as the toy, iteration 14). Our mechanism FORBIDS a crunch, so a
  finite book could only end by the grid stopping, with no precursor. Book PARKED: untestable within this model; P4 unchanged.
  Reopen only if data show dark energy heading below zero (which would also contradict Claim 1).

## Count every cell of the visible universe, whole past (Coalesce: 'what we can see is all there is', Oct 2026)
Proper 4-volume of today's visible region (comoving radius 46.5 Gly) over the whole past = 1.9e245 Planck cells; the counting
rule rho_DE ~ 1/sqrt(N) gives 2.3e-123 vs measured 1.1e-123 (factor 2.1). This is Sorkin's everpresent-Lambda estimate (predicted
before 1998). Counting each of N layers separately ruins it (2e3-2e7 too small), so if counting is right the layers must be
species inside one cell (ledger candidate 1), not separate places. SAME CATCH as iteration 21: the visible region grows, so the
count grows and the size tracks the horizon (fails the early-universe history) unless the count is fixed once ('why today'
returns). Not new; recorded as the best size estimate so far, not a solution.
  Coalesce (Oct 2026): 'time need not last as long as the universe; nothing needs to be counting' (tally is physical, no
  observer; say 'tally/record', not 'count'). Combined with the cell tally: if the size is set by the FINAL tally of the
  visible region (fixed fee, recorded once), 1/sqrt(N) matches the measured size when the tally reaches 4.4x today's, i.e. time
  stops ~6.5 Gyr from now (range ~0.3-14 Gyr for an O(1) rule constant 0.5-2). No crunch (consistent with iteration 29).
  CORRECTION (Coalesce clarified): time lasts exactly as long as the universe and does not need observers. So 'time stops,
  space remains' is NOT the idea: if the book ends, the WHOLE grid stops (space and time together). If instead the universe
  never ends (our coasting future), the final tally is infinite and this size route fails. In the grid, cells tick by
  themselves, so there is always a clock (Penrose's 'no clocks, no time' does not apply here). Untestable in advance in our model; 'why now' becomes typicality. Related literature: Bousso, Freivogel,
  Leichenauer & Rosenhaus 2010 ('time will end', arXiv:1009.4698); Penrose (no clocks without mass in the far future).
  Coalesce's fork (Oct 2026): Branch A, the Big Bang is the true beginning -> the universe (and time) also ends -> finite book,
  size from the final tally, end ~0.3-14 Gyr from now (untestable). Branch B, something existed before the Big Bang -> other
  big bangs could appear elsewhere -> no end -> size needs a memory mechanism. Caveats noted: a beginning does not imply an end
  in physics (it is an assumption, labelled as such); the size match was USED to set the end date, so it is a fit, not support;
  Branch A needs a second, independent number to count as supported. Coalesce's earlier 'smooth grid existed before the Big
  Bang' (arrow-of-time discussion) belongs to Branch B -- the two views must be reconciled.

## Watermark (primordial ripples) from the grid (iteration 30, arrow_of_time/) -- OPEN as an option, borrowed (Mukohyama 2009)
Cell jitter: n_s = 4, excluded. Horava z = 3: n_s = 1, excluded at 8.7 sigma. z = 3 - eta with eta = 0.013-0.017 fits (one number
for one number); predicts zero running (data consistent). Amplitude not predicted. Needs a derivation of eta to count.

## Time from position: 'horizontal and vertical cells give position; the combined position is time' (Coalesce, Oct 2026)
Two readings. (1) Literal: time = a combination of one point's coordinates (e.g. a diagonal) -> FAILS: one diagonal direction
would be special (space is the same in all directions to high precision) and walking backwards along it would be travel back in
time. (2) Global: time = a property of the WHOLE arrangement of cells (total cell count / overall size / how the arrangement has
changed). This is 'relational time' (Barbour, 'The End of Time'; York time = mean expansion of the slice, which is exactly the
K = 3H our preferred slicing uses; cosmologists already use the size of the universe as a clock). In our grid, cells are being
added, so the total cell count is a built-in clock that nobody has to read. Possible link to the book: the page number = total
cell count. Untested; no new prediction yet (relational-time models usually reproduce the same physics).

## Random cell addition driven by electrons popping in and out (Coalesce, Oct 2026) -- CLOSED (both readings)
Real free electrons: 99.98% were captured into atoms at recombination (z ~ 1100) and freed again at reionization (z ~ 7); the
expansion shows no stutter at either, and their density dilutes as a^-3 while the needed addition per volume tracks 3H -> no.
Virtual electron pairs (vacuum fluctuations, real: Lamb shift, Casimir): their total energy (m_e/M_P)^4 = 3e-90 is 3e33x too big
(the electron version of the cosmological-constant problem); the random leftover of pair events in our horizon history is 9e43x
too small; one pair would have to add ~1e29 cells; and their rate is the same at all times, so they act like a constant, not
the past history. The same leftover counted over PLANCK cells gives 6.9e-123 (6x measured; 2x with the whole visible past).
Lesson: if growth is random, the randomness lives at the cell level, not at the electron level.

## 'Time adds it': the random unevenness accumulates instead of being recomputed (Coalesce, Oct 2026) -- does not work alone
(1) Accumulating the random +/- of every cell ever added: leftover ~ sqrt(N_added) spread over a volume ~ N -> density ~ a^-1.5,
i.e. w = -1/2 (dilutes like thin matter): excluded by every w(z) measurement. (2) Accumulating the tension with long memory: the
memory-length fits (toy LESSONS iteration 1) give Delta chi2 worse than Lambda for >= 2 Hubble times; the shape needs ~1/3 Hubble
time (derived: Hubble friction). (3) A separate accumulated constant plus the short-memory jostle: iteration 13 says a POSITIVE
constant part must be small; only a slightly NEGATIVE one is liked (an accumulated random sum can have either sign -- noted).
Lesson: the shape needs forgetting, the size needs remembering; one process cannot do both. Two-part idea still needs a size
for the jostled part.
  Iteration 31 (quantum_gravity/size/): bucket fed by the same kicks, no new parameter: 18x the sponge, phantom at all z,
  Delta chi2 +28 / +35 / +20 vs Lambda -> EXCLUDED (pre-registered). A remembered size needs a separate channel, not the same
  kicks kept longer.

## Shaking makes it forget (Coalesce, Oct 2026) -- agreed for the SHAPE; points to a CONSERVED stamp for the size
Shaking scrambles arrangements and motions (non-conserved things) but cannot change conserved things (a shaken jar of marbles
forgets the arrangement, never the NUMBER of marbles). So: shape = non-conserved jostled tension (forgets, kappa = 3); size =
a conserved quantity stamped once. Borrowed homes: unimodular gravity (Lambda is an integration constant, conjugate to the
4-volume, i.e. to 'cosmic time'; Henneaux-Teitelboim 1989; Sorkin's 1/sqrt(V) is its uncertainty) and projectable Horava gravity
('dark matter as integration constant', Mukohyama 2009). Constraint from iteration 13: a separate POSITIVE constant must be
small, so the stamp should set the jostling's coupling strength A (how hard kicks count), not add a second term.
Untested; value of the stamp still unexplained.

## CORRECTION: the 'within 2x' of the visible-universe cell tally is AUTOMATIC, not a clue (checked Oct 2026)
1/sqrt(N4) of the region visible at ANY epoch equals the total density at that epoch within a factor 1.4-5.6 (a = 0.001 to 1;
analytic reason: N4 ~ (t/t_P)^4 and rho_total ~ 1/(G t^2), so 1/sqrt(N4) ~ rho_total in Planck units always). Today dark energy
is 69% of the total, so the match is guaranteed. It restates the 'why now' coincidence; it does not derive the size.
Using the edge of what we can EVER see (event horizon) = holographic dark energy (Li 2004): already excluded (iteration 23).
Using the region seen at one special moment (e.g. onset of acceleration) is again automatic (dark energy ~ total density then).
The size remains unexplained; the cell tally only says the counting rule's coefficient is O(1).

## Whole-workbook inversion (Coalesce, Oct 2026; iteration 32, book/README.md) -- OPEN, one testable half
Measured dark energy -> total tally of all space x all time. Closed sphere excluded (needs Omega_k <= -0.04..-0.10; data +0.002).
Flat wrap-around space allowed only in a narrow window: cubic torus side 27.5-38 Gpc (rule constant 1; up to ~60 for 2), just above
the CMB circle-search limit; time then ends within ~0-11 Gyr. Testable half: deeper CMB topology searches (COMPACT).

## Project the expansion forward, read dark energy at the end, validate with an independent equation (Coalesce, Oct 2026)
Claim 1 forward (Pantheon+ fit): no end. a ~ t^5 at late times, acceleration forever, dark energy fades slowly (0.80 of today's at
25 Gyr, 0.43 at 62 Gyr, 0.17 at 140 Gyr, 0.03 at 460 Gyr; ~ t^-2) but never runs out. 'How long' = forever in our model; an end
needs Branch A with an external rule (circular for the size). Validation chain that DOES exist: the same equation run backward
-> pre-registered binned w(z) (DESI DR3); and redshift drift (Sandage-Loeb, an equation taking H(z) as input): Claim 1 minus
LCDM = -0.5 to -0.7 cm/s over 20 years at z = 0.5-4 (LCDM drift +5.3 to -10.1 cm/s) -- below expected ELT precision (~cm/s).

## Published checks that take the dark-energy amount as INPUT (Coalesce asked, Oct 2026)
(1) Local dark energy from Local Group dynamics (Chernin, Karachentsev et al., A&A 507, 1271, 2009): local density 0.8-3.7x the
global value (20-30% accuracy). Bearing on our model: if the tension responded to LOCAL expansion (rho ~ adot^-1/2), it would
blow up inside bound regions (adot = 0) -> far above 3.7x -> excluded. Our theoretical home (VCDM / constant-mean-curvature
slicing: K = 3H uniform on each slice) makes dark energy uniform -> PASS. This fixes a reading: the law uses the slice's
global expansion, never local motions. (2) Maximum turnaround radius R = (3GM/(Lambda c^2))^(1/3) (Pavlidou & Tomaras 2014):
Local Group 1.4 Mpc, Virgo ~11.5 Mpc; Claim 1 vs LCDM differ by 1.4% -- far below measurement errors; consistent, not
discriminating. (3) ISW, growth, lensing, redshift drift: already in our fits/predictions or too small to separate.

## Voids: compare void sizes to read dark energy (Coalesce, Oct 2026; iteration 33, voids/) -- real method, weak for us
Void cosmology is established (BOSS DR12 void size function: w = -1.1 +/- 0.2; Euclid voids alone: w ~10%, FoM 17). Claim 1 vs
Lambda (same matter and early ripples): growth differs by <= 0.5% (lower after z ~ 1, a hair higher before); realistic void counts
amplify this 4-14x -> -1% to -3% fewer large voids at z = 0.5, +0.1-0.3% at z = 1. Distinctive sign change, but below void-only
precision. Useful only in combination. (A textbook-threshold first try gave spurious 5-40% ratios from an extreme tail; rejected.)

## Direct leftover check (Coalesce: speed + mass at each moment -> is the push constant?) -- direct_check/leftover.py
Friedmann leftover from real DESI DR2 expansion rates + Planck r_d and omega_m: omega_DE(z) = 0.378 +/- 0.034 (z 0.51), 0.388 +/-
0.038 (0.71), 0.300 +/- 0.032 (0.93), 0.279 +/- 0.067 (1.32), then large errors. One constant fits (chi2 5.4/5 dof; best 0.345 +/-
0.020 vs Planck-Lambda 0.311, ~1.7 sigma). Claim 1 (no fitting) fits equally (chi2 5.4/6). Its predicted peak is only ~1% high,
far below the ~10% errors. Method is right; precision must improve ~10x to see our shape this way.
  How much is left (direct_check/how_much_left.py): today 5.5-6.2e-27 kg/m^3 (~3.3-3.7 hydrogen-atom masses per m^3) across
  readings. Left at 25 / 40 / 60 Gyr: Lambda 1 / 1 / 1; Claim 1 0.81 / 0.61 / 0.44; w0wa formula (if extrapolated) 0.33-0.53 /
  0.07-0.15 / 0.01-0.04. Future part is projection only; w0wa is not a law.
  Wobble check (direct_check/tracer_split.py): leftover from LRG bins (z 0.51, 0.71) = 0.382 +/- 0.026 vs other tracers 0.297 +/-
  0.029: a 2.3 sigma step exactly where DESI switches galaxy type (z ~ 0.9). Claim 1 predicts only a ~1% difference, so even if
  real, the step is ~25x bigger than our model's peak; most likely a fluctuation or tracer effect. Not claimed as support.

## Size as a BALANCE between the grid's tension/strength and slack (Coalesce, Oct 2026) -- discussed, related to iteration 22
The grid's stiffness is Planck-scale (c^4/G; Planck density 5e96 kg/m^3); dark energy is 1e-123 of it, so a balance needs a tiny
ratio from somewhere. Natural ways to write it: (stiffness) x (l_P/L)^2 with L ~ horizon (tracks the horizon: the percentage-tip
failure; stick-slip threshold of iteration 22 came out as 'one cell per horizon-long row', same issue), or (stiffness) x (l_P/L)^4
with L = 88 micrometres (energy 2.2 meV). The second predicts gravity changes below ~0.1 mm if the balance length is physical;
Eot-Wash torsion balances see Newton's law hold to ~40-50 micrometres -> a simple 'slack length ~0.1 mm' is already squeezed.
Coincidence noted (not used): 2.2 meV is near the neutrino mass scale.

## Link tolerance: stretch to a limit -> elasticity gives (slack); break -> leak (Coalesce, Oct 2026) -- Family: iteration 22
Readings: (1) BREAK = a new cell is inserted: a natural answer to 'why cells are added' (expansion stretches links to tolerance,
they break, a cell fills in); cell size stays fixed on average (consistent with constant G, c). (2) Stored strain just below
tolerance acts like a constant energy (fixed fee): stiffness x strain^2 = dark energy needs a tolerance strain of 3.4e-62, about
0.3x cell size / horizon size today (1.2e-61): the 'why now' coincidence again (same as iteration 22's threshold). (3) A
tolerance that depends on how fast links are pulled (strain rate ~ H) gives rho ~ H^-1/2, the s = 0 law, excluded at 5-6 sigma
(stretch_scan). (4) LEAK: energy leaking from the tension into dark matter or radiation is limited by DM constancy (few %) and
Delta N_eff < 0.107. Reading (1) kept as a picture; (2)-(3) do not set the size.

## Thresholds: how much dark energy it takes to affect matter vs the grid (Coalesce, Oct 2026)
To make expansion speed up today: rho_DE > rho_m/2 = 1.3e-27 kg/m^3 (measured 5.9e-27 = 4.3x this). Effect on the grid tension:
1.1e-123 of the stiffness (negligible; the grid does not notice). Upper window (Weinberg 1987): dark energy must not take over
before galaxies assemble: rho_DE < ~rho_m(z_gal) = 7e-26 to 9e-25 (z 2-6); measured is 0.6-8% of that maximum. So the value sits
in a 'Goldilocks' window: big enough to matter now, small enough for galaxies. This EXPLAINS the size only with selection
(many regions with different random stamps; observers arise only where galaxies form) = Coalesce's Branch B (other big bangs
elsewhere) + a random per-region stamp. Borrowed: Weinberg 1987 (predicted a small non-zero value before 1998), Martel, Shapiro &
Weinberg 1998. Not adopted; it is selection, not a mechanism.

## Quantum-gravity steps run proactively (Oct 2026)
- Iteration 34 (growth/): link breaking: explains cell addition and sqrt(N); cannot give the 1/3-Hubble memory (needs links to
  stretch ~165%, storing ~Planck energy) or the size. Memory stays with Hubble friction.
- Iteration 35 (arrow_of_time/): watermark eta from layers saturating the species bound: natural size c/(16 pi^2) = 0.003-0.019
  brackets the needed 0.013-0.017, but coefficient and sign are uncomputed -> consistent in size, not a prediction.
- Iteration 36 (stamp/): conserved stamp built into the action (unimodular-type, ghost-free): C is exactly conserved (shaking
  cannot erase it), but the classical action allows any value; hbar uncertainty gives 1e-246 (far too small); cell discreteness
  gives 1/sqrt(N4) = the cell tally. All three QG routes converge on the same fork: past tally (fails history) or whole finite
  history (Branch A book; testable half = small flat wrap-around universe).
  Iteration 37 (direct_check/iter37_both_options.*): both size options vs the direct leftover. Tracking (option 1) EXCLUDED by
  low-z data alone (chi2 154/5; 37/3 without red-galaxy bins). Fixed stamp (option 2) fits (5.4/5; 0.14/3). The 'rise toward
  today' (p = -0.72, ~1.9 sigma) disappears without the red-galaxy bins (p = -0.10 +/- 0.8) -> not robust; no revision.
  Iteration 38 (book/): wrap-around cube with side 27.5-38 Gpc vs real Planck low-l TT: Delta chi2 -0.6 to -0.1 (quadrupole 3-14%
  lower) -> allowed, not decisive. Testable half survives; decisive test = repeated-pattern / anisotropy searches (COMPACT).

## QG: Einstein gravity from the grid at large scales (iteration 39/39b, quantum_gravity/emergence/)
Well-shaped cells: grid action -> Einstein action (ratio 1.12 at 384k cells, error ~1/m, converging to 1). Fully random Delaunay
grid: no convergence at 4k-64k cells (scatter ~1, sliver cells). Constraint: cells must be well-shaped (as in CDT) or gravity read
off a coarse-grained grid. First run failed partly by design (bump too narrow); one revision bug (corner points) caught by the
flat-space check and discarded.

## QG: black-hole entropy 1/4 (iteration 40, quantum_gravity/entropy/) -- consistent, borrowed theorem
With gravity induced by the N layers (Sakharov), entanglement entropy = A/(4G) automatically (Jacobson 1994; Susskind-Uglum
1994) for scalar fields like our tension field. The grid's measured entanglement (s0 = 0.0603 per cell area) then fixes
a = 0.49 sqrt(N) l_P (species-bound factor, previously unknown). Window: N 2.9e7-5.2e15, cell 4.3e-32 to 5.7e-28 m.
  Coalesce (Oct 2026): maybe tidy cells are needed only because of HOW curvature is defined. Agreed in principle: the
  tidy-cell requirement belongs to Regge's definition (deficit angles on single links). Definitions built for randomness are
  known to converge on random grids: Ollivier-Ricci curvature (optimal transport between neighbourhoods; van der Hoorn et al.,
  PRR 3, 013211, 2021) and the causal-set Benincasa-Dowker action (averages over many points; converges in the mean with a
  smearing scale). Revised constraint: either tidy cells + Regge, or random cells + a smeared/nonlocal curvature definition.
  NEXT: test Ollivier-Ricci on our random grid against the known curvature.
  Iteration 41 (emergence/): Ollivier-Ricci on the random grid: ratio to the predicted curvature 18 -> 13 -> 3.7 -> 3.0 +/- 0.9 for
  neighbourhoods of 300 -> 3700 points; right sign, clear trend, but the pre-set criterion (within 25%) is not met and the kill
  line (>50% off) is crossed at reachable sizes. Inconclusive; far better than Regge on random grids (no trend).
  Iteration 41b: with common random points, Ollivier-Ricci on the RANDOM grid gives 1.18 +/- 0.12 x the true curvature (~2100
  points per neighbourhood) -> PASS. Coalesce's point confirmed: tidy cells are needed only for Regge's link-by-link definition;
  neighbourhood-averaged curvature works on the random Mosaic.
  Coalesce's framing adopted (E14): tidy cells are what GR sees at the averaged level; the quantum level is random. Switch-over
  at the neighbourhood scale eps (~6-8 cells). Matches CDT/Horava 'dimensional reduction' (effective dimension ~2 at small scales).
  Iteration 42 (emergence/): spectral dimension on the random grid. Plain: ~4 then discreteness, no plateau at 2. With z = 3
  switching on at ~6 spacings: plateau d_s ~ 2.0-2.4 (as CDT/Horava). Requires the switch >~ 6 cells above the cell scale -- the
  same scale as the curvature-averaging neighbourhood. Consistent two-level picture; reduction itself is borrowed (z = 3).
  Iteration 44 (emergence/): tension field + thermal relic on the random grid: memory 0.96 x 1/(3H), region averaging slope -0.90
  -> the shape ingredients (memory, sqrt(N)) hold on the Mosaic itself. Size (coupling) still by hand.
  Iterations 43-43c: curvature profile on the random grid by neighbourhood averaging. Centre and r = 0.2 match (global method),
  the edge incl. its negative sign matches (local method); r = 0.35 unresolved; each comparison method biased in the other's
  region (shear vs second-order density error) -- method issues, diagnosed. Full action not yet established.

## QG: the averaged random-grid action becomes Einstein's (pen-and-paper, Oct 2026) -- DERIVED (spatial part)
Ollivier expansion (borrowed) + six-direction averaging (trace gives R; +/- pairs cancel gradient terms) + total derivatives ->
S = Einstein + eps^2 (a R^2 + b Ric^2) + ...; leading coefficient measured on our grid 0.99 +/- 0.08. Real-universe corrections
<~ 2e-61 (curvature-squared) and <~ 3e-39 (noise per cm^3). Open: a, b; the time-stretching part on a random grid.
  Iteration 45 (emergence/): time part read from link-length changes on the random grid: uniform expansion exact (-6H^2),
  gravitational-wave kinetic term 0.993 of exact. With E15: full ADM action from the averaged random grid; lambda = 1 for GR is a
  parameter of the base (not derived).

## Why lambda = 1? (quantum_gravity/lambda/) -- NOT explained by the grid as built; route proposed
Data: lambda - 1 in [-0.008, +0.017] (our N_eff estimate), published 0-0.1 (BBN). Naive preferred-frame grid gives lambda ~ -0.5
(non-covariant cutoff; 'Lorentz violation percolates', Collins et al. 2004). Routes: (1) grid random in SPACETIME (statistically
Lorentz invariant, Bombelli-Henson-Sorkin) -> covariant induced gravity, lambda = 1; preferred slicing only in the dark-energy
function (2) (VCDM). Cost: z = 3 small-scale results must be re-derived. (3) RG flow to lambda = 1 (2-D only). Next: compute induced
lambda on a spacetime-random vs space-random grid.
  lambda follow-up: naive -0.5 WITHDRAWN (missing contact terms). Iteration 46b: grid random in space AND time is frame-free
  (diamond counts identical at rapidity 0/1/2); ticked grid carries a frame. Adopted (Coalesce: time is its own dimension): cells
  random through spacetime; the 'now' set by the universe's contents (constant-K slicing) and entering only via dark energy ->
  lambda = 1 by symmetry. Cost: re-derive the z = 3 small-scale results on a spacetime-random grid.

## Two sectors (quantum_gravity/lambda/two_sector.md) -- structure adopted, leakage factor open
Frame-free gravity from N layers on a spacetime-random grid (lambda = 1; small-scale dimension 2, causal-set result) + ONE frame-
dependent field (tension/slicing: Claim 1, the 'now', z = 3 watermark; a frame-free grid alone cannot print the watermark --
Amelino-Camelia et al. 2013). Leakage ~ c/N: graviton-speed bound gives N >~ c x 1e15 -> for c = 1 the layers sit at the TOP of the
window (cell 2.5-5.7e-28 m, at the gamma-ray-burst limit: near-testable). Open: compute c; check electron-sector leakage (Claim 2).

## Outside check: a Gemini reading of our equations (Oct 2026) -- answers/gemini_check.py
- CONFIRMED: Claim 1 algebra (w = -1 - q/6; matter era -1.083; crossing z = 0.66; future attractor a ~ t^5, w -> -0.867); the
  action's variation; memory version (crossing z = 0.45, matter era ~ -7/6); n_s = 0.9737 <-> eta = 0.013 (fitted, accommodation).
- CORRECTED: (1) de Sitter (w -> -5/6) is never reached under Claim 1. (2) (aH)_rec/(aH)_0 = 21, not 33 (Omega_m omitted);
  rho_DE(rec)/rho_DE(0) = 0.22, not 0.17. (3) m_e +1% gives r_d ~ 145.6, not 143-144, and H0 ~ 69.5, not 71-73: tension NOT
  solved. (4) rho_P/sqrt(N4) 'without fine-tuning': automatic (equals ~1/(G t^2) at every epoch), not a derivation. (5) lambda
  in our model is the K^2 weight (= 1 by symmetry), not a screening length, quartic coupling or exponent (exponent is 1/2).
  (6) Gemini's m_e mechanism (a field gradient holding m_e at 1.01) is not in our model; Claim 2 remains unexplained.
- NEW (answered): memory version's far future: a ~ t^3, w -> -7/9, aHX -> 3/16 (checked numerically).

## Iterations 47-49: equations on the grid, leakage, electron (Oct 2026) -- quantum_gravity/dynamics/README.md
- 47a PASS: the computer, given only the grid action, finds the Friedmann + Claim 1 history (2e-9); acceleration equation automatic.
- 47b/c: waves on a random grid travel at the right speed in every direction (0.03%); NEW: the random grid scatters waves
  (loss ~ k^2.7); negligible for real gravitational waves. Packet-speed check met only at ~2%, not the pre-registered 1%.
- 48: leakage c = 0 at tree level; needs Claim 1's K averaged over > 0.03 mm; horizon-scale Delta lambda = Omega_DE/6 (OPEN:
  perturbation calculation). LOST: cell size no longer pinned to the gamma-ray-burst limit (window 4e-32 .. 5.7e-28 m).
- 49: no Lorentz violation (scalar coupling); the dz = 30 switch shape FAILS the methanol z = 0.89 bound for z_s <= 150 -> sharper
  switch required (z_s/dz >~ 5). Accommodation, CMB unaffected.

## Iteration 50: horizon-scale growth (Oct 2026) -- quantum_gravity/perturbations/
- CLOSED (passed as consistency check): the frame field's horizon-scale shift (Delta lambda = Omega_DE/6) changes growth by
  < 1e-5 on survey scales and a few % only near the horizon (cosmic-variance limited). Not a new prediction. One revision
  recorded (radiation inconsistency in the code check).

## Iteration 51: sources of the watermark tilt eta (Oct 2026) -- arrow_of_time/
- CLOSED: 'z = 3 phase ending' (crossover) -- forces running alpha_s ~ 8(n_s - 1) ~ -0.2 in a radiation era; 43 sigma excluded.
- SURVIVES: constant anomalous exponent z = 3 - eta (eta = 0.013-0.018, radiation era), no running; frame-field d_s = 2.004-2.006.
- OPEN: derive eta (loop calculation). Still accommodation.

## Iteration 52: curvature-squared coefficients a, b (Oct 2026) -- quantum_gravity/emergence/PREREG_52.md
- FAILED to determine a, b (discretisation-dominated; memory limit). Leading Einstein term confirmed (0.6%). The eps^2 R^2 form is
  now labelled an assumption (an eps^1 non-analytic piece is not excluded). Consequence unchanged: unmeasurable either way.
- Possible future route: analytic higher-order expansion of W1 between small balls, or a smarter (symmetry-reduced) transport solver.

## Iteration 53: size of dark energy from the QG piece (Oct 2026) -- quantum_gravity/size/PREREG_53.md
- Coalesce: the answer must come out of the QG piece. Done: sprinkled cells -> Poisson spread of the 4-volume tally -> stamp size,
  now with OUR cells (a = 0.49 sqrt(N) l_P). Result: rho_DE = c_rule (4.15/sqrt N) rho_P/sqrt(N4_book).
- Ties dark energy's size to the number of layers: N <= 41 (c_rule 1) to 163 (c_rule 2); cells 1-6 Planck lengths; book finite.
- Lifts the old N >= 2.9e7 floor (it was about dark-energy lumps; one uniform stamp has none). Cost: Claim 1's beta = 1/2
  loses its layer-jostling motivation.
- Testable: wrap-around space just beyond 27.5 Gpc (CMB repeated patterns); no energy-dependent photon delays (null).
- Free choices 3 (c_rule, independent layers, whole-book stamp): partly accommodation. SM count ~118 fits only for c_rule >~ 1.7.

## Iteration 54: non-quantum size of dark energy -- the electron pays (Oct 2026) -- electron_pays/
- Switch at 'Compton rate = expansion rate' (z 124) predicts delta = 0.60%; measured 0.99 +/- 0.49% (0.8 sigma). Look-elsewhere:
  4 criteria tried (one 4.1 sigma off).
- SURPRISE: reionisation re-couples gas to the CMB (Compton/H up to 1.95 at z ~ 7) -> any reversible switch excluded; handover
  must be one-way.
- FORK: electron route vs cell-tally route (iteration 53). Tests: delta to ~0.25% precision; 21-cm step 11.4 MHz; CMB topology.

## Iteration 55: two-level rule (Coalesce) for dark energy's size (Oct 2026) -- two_levels/
- Electron route has a QG twin (unimodular stamp grows by what matter loses; one-way = a tally cannot shrink -> free choice removed).
- Tally route has a GR twin (whole-history average in a finite spacetime, sequestering): 0.18-0.41 x measured, automatic.
- Unified: QG sets how much, GR says who pays (electrons at decoupling) -> delta = 0.60% predicted. Hole: why 0.6% / why at
  Compton decoupling is not derived from the grid.

## Idea (Coalesce, Oct 4 2026): emergence needs pops
- Whether or not the universe ends, space and time are EMERGENT; emergence needs things to pop in and out to work. Why it must
  be so should come from the quantum side.
- Links to existing pieces: cells scattered randomly in spacetime (iteration 46b) are themselves 'pops'; the grid must keep
  adding cells (E6); the stamp is a tally of pops (iterations 53, 55). Open question it may answer: why the ELECTRON holds the
  dark-energy stamp and pays at decoupling (iteration 55 hole). Candidate: the electron is the lightest charged particle, so
  its pops (virtual electron-positron pairs) are the largest and most common charged ones. Status: OPEN, to brainstorm.

## Iteration 56: pops vs the electron's 0.6% (Oct 2026) -- pops/
- 14 pre-declared countable numbers: one hit, alpha = 0.73% (not blind; lead only). 1/N (layers) merely consistent at N = 163.
- If delta = alpha: payday z = 116, 21-cm step 12.1 MHz, CMB 0.5 sigma; zero free choices for delta IF a mechanism is found.
- OPEN: mechanism for 'extra mass = alpha x m_e while hit by light, released when hits stop'.

## Iteration 57: delta = alpha vs known facts (Oct 2026) -- pops/
- Passes CMB+BAO+SN (Delta chi2 -3.5, H0 69.2) and BBN (0.7-1.5 sigma). Local version excluded by white dwarfs (>150 sigma):
  mechanism must be global and one-way. 'Field energy outside pop size' gives alpha/2 (miss). 'Frame lock' = right structure,
  no factor. Lead, not result.

## Iteration 58: open-pop mechanism (Oct 2026) -- pops/
- Pair at the electron's pop size has Coulomb energy alpha m_e c^2 exactly -> 'each locked electron holds one pop open'.
- Proton version excluded by 4e12 -> lock must be electron-mediated (rule, not yet derived). Lead strengthened, not proven.

## Iteration 59: dark-matter particle mass, two-level rule (Oct 2026) -- ocean_origin/
- GR twin: cold + collisionless only. QG: 2 hits of 11 (m_e/alpha^2 = 9.60 GeV, m_p/sqrt(alpha) = 10.98 GeV); 6% by chance -> leads only.
## Matched-circles CMB test: BLOCKED here (Planck archives IRSA/PLA refused by the network policy; healpy not installed).
  Needs the Planck SMICA map attached, or the domains allowed by an admin.

## Iteration 60: why only electrons (Oct 2026) -- pops/
- R1: only particles smaller than their own pop size hold pops -> electrons yes, protons/nuclei no (motivated rule, proposed after
  the proton problem; general, not hand-picked). Payday collective. Open: timing of release; derive R1 from the grid.

## Iteration 61: first-minutes interactions (Oct 2026) -- first_minutes/
- Light scatters off electrons through open pairs; r_e / pop size = alpha exactly -> alpha, electron-only rule and timing from ONE
  process. Zero-parameter dark energy: 1.24 x measured (payday z = 124); exact match needs z = 116. Positrons gone by ~1 hour.

## Iteration 62: wrap-around cube vs Planck SMICA (Oct 2026) -- topology/
- First run's method check FAILED (coarse orientations) -> recorded revision with exact rotations (3000 orientations).
- 20 Gpc cube ruled out by our pipeline; 30-35 Gpc cubes indistinguishable from infinite space with this data/method;
  40-60 Gpc nothing preferred. Look-elsewhere p = 0.52. Book route: NOT tested by this map (beyond the last-scattering sphere).

## Idea (Coalesce, Oct 4 2026): the 24% must show up in TODAY's data
- Zero-parameter electron payment gives dark energy omega_DE = 0.386 (physical units) vs the LCDM/CMB-inferred 0.311.
- Where it could already be visible: (1) local expansion rate: with omega_m = 0.143 (CMB), H0 = 72.7 vs SH0ES 73.0 +/- 1.0;
  (2) DESI's direct leftover at z ~ 0.5-0.7 (red galaxies): 0.382 +/- 0.026. But DESI at z > 0.9 gives 0.297 +/- 0.029 and the
  CMB-based fit gives 67.4: the disagreement is the Hubble tension itself. Reading to test: the extra ~20% of dark energy acts
  only late (after z ~ 0.8). Known risk: late-time-only fixes usually fail supernova + BAO shape tests. To run, pre-registered,
  in the full pipeline (Planck + ACT + SPT + DESI + supernovae + SH0ES).

## Iteration 63: the 24% audit (Oct 2026) -- electron_pays/
- NOT solid: payday convention (k = 0.5-2) spans 0.54-2.76 x measured; Claim 1 exponent spans 1.04-2.34. Rule followed: the
  today's-data (H0 / late switch) test was NOT run. Electron route = dark energy to within ~x2 from first principles.
- Next: derive a convention-free payday law; DESI 2027 to fix the exponent.

## Iteration 64: threshold-free size (Oct 2026) -- electron_pays/
- Real calculation (gas-temperature hold, gradual one-way release): 26 x measured (beta 1/2); 20-66 x (measured beta);
  second measure 9 x. The near-match 1.2 x was an artefact of a sharp payday. 'All electrons pay alpha' FAILS.

## Iteration 65: excess into light? (Oct 2026) -- electron_pays/
- X-ray light (physical) EXCLUDED: extra optical depth ~6.5 vs 0.015 allowed (f_max ~5e-6). Soft light allowed by FIRAS but no
  mechanism. Neutrinos/gravitons/grid vibrations invisible. Electron route as size-setter: no testable surviving version.

## Question (Coalesce, Oct 4 2026): where does the uncertainty principle / energy borrowing act in our model?
- Pop size = hbar/(m c) IS the energy-time loan (a pair borrowing 2 m c^2 lasts ~hbar/(2 m c^2)); alpha m c^2 follows from it.
- Loans must be repaid -> ordinary pops make no net payment: consistent with the electron-pays failure (it. 64-65).
- The quantum size route (it. 53, Sorkin) is an uncertainty relation: dark-energy stamp x 4-volume ~ hbar.
- In GR the expansion rate K and the volume are a conjugate pair (York time): Claim 1 depends on K -> possible place where an
  uncertainty relation could set Claim 1's exponent. OPEN idea, not computed.

## Iteration 66: which tally gives the 1/2 (Oct 2026) -- uncertainty/
- Today's data: SPACE tally (Claim 1, cells across the comoving horizon) beats LIGHT tally (sqrt eta) by 16-21 and CLOCK tally
  (sqrt t) by 60-98 in chi2. Claim 1's 1/2 = square root of a horizon-crossing cell tally (replaces 'jostling layers').
- OPEN: why one-dimensional, why original comoving cells.

## Idea (Coalesce, Oct 4 2026): why a line, not a volume
- Time vertical, space horizontal. Tallying a VOLUME (space x time) would need time to be finished ('max time'), which makes no
  sense if time is emergent and keeps going; the tally is the current row of space, renewed as time passes.
- Fits: past/whole 4-volume tallies already fail (it. 36-37); the space tally across the horizon wins (it. 66).
- Reconciliation needed: the TOTAL count of cells keeps growing, but the count IN VIEW across the horizon shrinks once expansion
  accelerates (cells leave the horizon) -- dark energy follows the row in view, not the running total.
- Testable: a line tally gives exponent 1/2; a slice-area tally 1; a slice-volume tally 3/2. Data: 0.63 +/- 0.22 (area and volume
  disfavoured, volume strongly). DESI 2027 (+/- ~0.1) can confirm 'line'.

## Idea (Coalesce, Oct 4 2026): fixed supply spread over more space
- A FIXED TOTAL set at the start, spread over growing space, dilutes like matter (density ~ (1+z)^3): at z = 0.93 it would be
  7.2 x today's, but DESI's direct leftover there is 0.300 +/- 0.032 vs ~0.31 today -> excluded (that version would also not
  accelerate the expansion).
- The version that works: a fixed supply PER CELL, set at the start (the conserved stamp, E10), with the grid adding cells as
  space grows (E6) -> total grows with space, density stays ~constant; dark energy's SHARE of the universe grows because matter
  dilutes (0 early -> 68% today) -- that is the real 'percentage' effect. Claim 1's small rise/fall (~7%) rides on top (row in view).

## Idea (Coalesce, Oct 4 2026): use dark energy's size as INPUT to quantum questions, test them, infer the why
Candidate questions (dark-energy energy scale 2.24 meV, length ~88 micrometres):
- neutrino masses (lightest = 2.24 meV -> sum 61 meV; DESI DR2 + CMB bound ~64 meV; oscillation minimum 58.8 meV);
- sub-millimetre gravity (Eot-Wash: inverse-square law holds down to ~50 micrometres; our frame-field averaging scale 27 micrometres);
- does uniform vacuum energy gravitate? (unimodular stamp: no, only the tally fluctuation; equivalence-principle tests: bound
  vacuum energy inside matter does gravitate -- MICROSCOPE 1e-15).
To run pre-registered, with look-elsewhere stated.

## Iteration 67: neutrino mass from dark energy (Oct 2026) -- neutrinos/
- m_lightest = (rho_DE)^(1/4) = 2.24 meV -> sum 61.3 meV: passes (58.7-64.2) but weakly (66% of a broad prior passes; normal
  ordering is required by DESI anyway). Consistent, not evidence; no inference yet.

## Iteration 68: vacuum-energy route to the size (Oct 2026) -- vacuum/
- Explains 'tiny, not 10^120'; size within 0.04-35 x measured across 8 conventions (two near 1: 1.00 and 0.69; ~20% chance).
  Not a prediction. Needs: cell size, which 4-volume, why the stamp freezes.

## Question (Coalesce, Oct 4 2026): is dark energy an artefact of incomplete gravity on cosmic scales?
- Our model already IS this kind of theory: Claim 1 is a term in gravity's own action (a function of the expansion rate K),
  not a substance; only the frame field carries it (VCDM class). The 'size' is then the strength C of that gravity term.
- Modified gravity relabels, not removes, the size question: any modification that accelerates today needs a scale ~ H0
  (or the 2.24 meV / 88 micrometre scale). Known modified-gravity families: many killed by GW170817 (graviton speed); DGP
  self-accelerating branch disfavoured; f(R) needs screening and still a chosen scale.
- Today's-data tests that separate 'gravity changes' from 'energy': growth vs expansion (f sigma8, weak lensing S8),
  gravitational-wave vs light distances (standard sirens). Our model: G_eff = G below the horizon (it. 50), so it predicts NO
  growth anomaly beyond what the expansion history implies.

## Iteration 69 + GR track (Oct 2026) -- gr_track/
- GR-allowed (non-crossing) dark energy: -2.0/-3.2/-2.6 vs Lambda with 2 extra numbers; Claim 1 -5.4/-7.2/-6.8 with none.
- GR + hbar gives NO size (free constant; vacuum 2e31-6e120 too big; unimodular removes it but leaves the value free).
  Discreteness (the grid) is the only added ingredient that yields a size. GR and grid agree on Einstein eqs, BH entropy, growth.

## SR and the two gaps (Coalesce, Oct 4 2026) -- gr_track/G0c
- SR (Milne picture): time zero = one event (light-cone tip); 'now' = equal-proper-time hyperboloids = our constant-K slices;
  space open (negatively curved). Grid needs finite -> compact hyperbolic space: curvature radius 76-128 Gpc, volume >= 36-170 x
  visible. Testable: Omega_k > 0 (now ~2 sigma). Compact space -> preferred frame (Barrow & Levin) = our frame field.

## Iteration 70: smallest length (Oct 4 2026) -- light_cone_model/
- Black-hole entropy -> l = 2 l_P -> dark energy 4.4 x; Einstein 8 pi -> 0.69 x (but 2 pi nats per element). Not pinned (0.35-4.4 x).

## Iteration 71: black-hole-like dark-energy horizon (Oct 4 2026) -- light_cone_model/
- Derived holographic c_h = 0.715; size 0.57 x with today's horizon but not pinned self-consistently; shape EXCLUDED by today's data
  (+44 to +47 in chi2). Dark energy is not 'horizon-filling' like a black hole.

## Thought experiment (Coalesce, Oct 4 2026): remove matter, keep only dark energy -- light_cone_model/only_dark_energy.txt
- Constant dark energy alone = de Sitter: every moment identical (no clock, no 'now'), horizon 5.37 Gpc, glow 2e-30 K, maximum
  information 3e122. Its size IS the statement 'the universe holds at most ~1e122 units of information'.
- Fading (Claim 1) dark energy alone: a ~ t^5, history continues (a clock remains), horizon grows ~ t, rho x horizon^2 constant
  (holographic-type, c_h = 1.25 emerges, not imposed) -> information capacity keeps growing; dark energy ~ 1/information.

## Thought experiment (Coalesce, Oct 4 2026): only matter, no dark energy
- Flat: decelerates forever (a ~ t^(2/3)), age 2/(3 H0) = 9.7 Gyr -- younger than the oldest stars (~12-13 Gyr) and no acceleration
  (supernovae) -> not our universe. No event horizon: everything eventually comes into view; a clock always remains.
- Open (Light-Cone Model curvature): matter thins out and the universe tends to a = c t -- the empty light cone of Special Relativity.
- Closed: re-collapses -- the only matter-only way to end time (book closes), but data say flat/slightly open.
- Matter is the 'fixed total supply' picture (density ~ 1/volume); dark energy is not.

## What sets the starting strength C? (Oct 4 2026) -- light_cone_model/what_sets_C.py / .txt
- C = 3.13 x today's critical density = the dark-energy density the one equation would have in the EMPTY light-cone (SR) state.
- The fading law is a pure power (no built-in scale): its shape alone cannot fix C.
- Far future: rho x horizon^2 -> 0.1865 c^4/G for ANY C. Matching hbar c/(2 l^2 L^2) there gives l = 1.64 l_P (new candidate,
  between Planck 1 and black-hole 2). Today we sit at 0.58 of that attractor value.
- Split of roles: the smallest length sets the SIZE scale; C sets WHEN dark energy takes over (z ~ 0.68) -> C is the 'why now' number.

## Iteration 72 (Oct 4 2026): reverse calculation from today's measured dark energy -- light_cone_model/PREREG_72.md, iter72_reverse.*
- Capital C renamed D0 ('dark-energy dial') to avoid confusion with c.
- Fading history: dark energy overtakes matter at z = 0.32 (t = 10.0 Gyr); acceleration begins z = 0.67 (t = 7.5 Gyr). Age 13.74 Gyr.
- R1 (matter hits the quantum ceiling): matter x event-horizon^2 at the crossing = 0.76 of the far-future value -> PASS by the
  pre-set 30% rule, but weak (2 horizon choices, one of 5 tests, 24% off). Lambda gives 0.53 x, so it does distinguish the two.
- R2: acceleration starts 3.9 Gyr after the star-formation peak; crossing 6.5 Gyr after (clue only).
- R3: D0 = 3.13 x critical = 5e-123 Planck density, scale 3.28 meV; today's dark energy scale 2.24 meV equals our derived lightest
  neutrino mass (2.24 meV) -- flagged as look-elsewhere / possibly circular, not counted.
- R4: the empty light-cone state (aH = c) never happens; aH/c bottoms out at 18.5 at z = 0.67, exactly when acceleration starts.
- R5 (information counts): FAIL by 1e18 and 1e33.
- Correction: what_sets_C item 4 used the Lambda horizon; fading gives 0.86 of the far-future value today (horizon 6.24 Gpc).

## Iteration 73 (Oct 4 2026): idea 2 cannot set 'now' -- light_cone_model/PREREG_73.md, iter73_invariance.*
- Matter x event-horizon^2 at the crossing = 0.759-0.761 x the ceiling for EVERY dial setting (crossing anywhere from the
  future to z = 1.25); Lambda: 0.53 x for every setting. Expectation (invariance) confirmed.
- Why: matter + fading dark energy have no built-in scale; the dial only slides the whole history in time. The 76% 'pass' of
  iteration 72 carried no timing information. Same reason the fading shape couldn't fix D0.
- General lesson: NO combination of cosmic densities and horizons can explain 'why now'. The timing needs an absolute clock
  from outside cosmology: atoms/stars/black holes (hbar, G, particle masses) -- idea 3 -- or observers (idea 5).
- Data fit for idea 2 cancelled (nothing to fit).

## Iteration 74 (Oct 4 2026): is the dial set at the Big Bang? -- light_cone_model/PREREG_74.md, iter74_bang_dial.*
- Fading law run back to the Bang (extrapolation flagged). Dark energy's share of the total: 3e-140 (Planck time), 6e-64
  (electroweak), 2e-49 (QCD), 6e-34 (first 3 minutes), 4e-12 (equality), 3e-10 (transparency), 0.685 today.
- 12 pre-registered comparisons (order-one share; holographic 1/3.3e122): NO hits. Closest: holographic at Planck time, off by 1e17.
- Its absolute density barely moves: 1e-138 -> 1e-123 Planck density over all of history, while everything else drops by ~1e123.
- Lesson: with the fading law, setting the dial at the Bang needs a share of 1e-140 put in by hand -- the old fine-tuning
  problem comes back. Either the law is different near the Bang (untested), or the dial is set LATE, by something with its own
  clock that switches on after the Bang (stars / black holes: idea 3).

## Iteration 75 (Oct 4 2026): 'starts big at the Bang, fades fast, freezes' vs the early record -- PREREG_75.md, iter75_fade_freeze.*
- Start: share 1/2 at the Planck time. n = 3 (matter-like): impossible. n = 4 (radiation-like): EXCLUDED (16% at 3 minutes vs 4%
  limit; 4.5% at transparency vs 0.36%). n = 6 (kination, a field's pure motion energy): PASSES both limits easily.
- n = 6 freezes at T = 52 MeV (constant endpoint) or 10 MeV (fading endpoint). The 52 MeV is x2.9 from QCD (150 MeV) -- inside the
  x3 window, but disclosed in advance as seen before registering; counts for nothing (1-in-3 chance level).
- Physics picture: a field rolls fast (energy drops as a^-6), then stops on a plateau; the plateau height becomes dark energy.
  That height is a free number -> the dial is MOVED (to 'how high the plateau'), not explained.
- Today's data cannot test the kination stage (it leaves dark energy far below the early limits); a boosted primordial
  gravitational-wave background is the future test.
- Bang question closed for now: the early record allows a big start only via the fastest possible fade, and the dial survives.

## Matter-free universe: how fast does dark energy take over? (Oct 4 2026) -- light_cone_model/no_matter_takeover.*
- Only curvature (the empty light cone, a = c t) + fading dark energy with today's dial D0 = 3.13 x critical.
- Accelerates from the very first moment (the empty cone coasts, so any dark energy tips it). Share 10% at 2.7 Gyr, 50% at 7.8 Gyr,
  90% at 18.8 Gyr, 99% at 37 Gyr: a slow, gradual handover. The dial's own clock: 1/sqrt(8 pi G D0/3) = 8.2 Gyr.
- Real universe: acceleration starts at 7.5 Gyr -- close to the matter-free 50% point (7.8 Gyr). Not yet known whether that is
  generic; check by varying the amount of matter with the dial fixed.

## Iteration 76 (Oct 4 2026): dark-energy-free universe + variance -> 'why now' = 'why this size' -- PREREG_76.md, iter76_variance.*
- Dark-energy-free (same matter + open curvature): decelerates forever; the empty light cone takes over only at 22,000 Gyr
  (50%). Matter has no clock: rho_m = 1/(6 pi G t^2) to 0.5% at 1 and 13.8 Gyr whatever the amount of matter.
- Variance: matter x 1/4 ... x 4 (16-fold) moves acceleration onset only 6.70 - 8.31 Gyr (-10% / +11%); dial x 1/2, x 2 moves it
  x1.38 / x0.73 (close to D0^-1/2). All expectations met.
- Result: 'now' (acceleration onset, 7.47 Gyr) = 0.91 x the dial's own clock 1/sqrt(8 pi G D0/3) = 8.2 Gyr. Matter only adds the
  early braking. 'Why now' and 'why this size' are ONE question.
- Honest note: standard cosmology already has this (t_Lambda ~ 1/sqrt(G Lambda)); our model reproduces it with a weak matter
  dependence. The remaining coincidence, in its standard form: why is the dial's clock (8 Gyr) close to the lifetime of stars
  (when observers exist)? Stellar lifetimes are set by hbar, G, particle masses, alpha -- a genuine absolute clock.

## Discussion (Oct 4 2026): are we just switching the why-now question? + time at particle scales
- Honest status: partly yes. Iterations 72-76 did not answer 'why now'; they showed it is NOT a separate question from 'why this
  size' (two unknowns -> one) and excluded three routes. The coincidence 'dial clock ~ star lifetimes' is the original puzzle in
  its standard form.
- Particle-scale time (established facts): massless particles have no proper time (photons don't age); mass = a built-in clock
  (Compton frequency mc^2/h, measured with atom interferometry, Lan et al. 2013); a massless universe has no clock or ruler
  (conformal symmetry); clocks 'switch on' when the Higgs gives mass (electroweak era); weak force breaks time-reversal
  (BaBar 2012); quantum gravity's basic equation has no time ('problem of time'; time from correlations, Page-Wootters).
- Lead: dark energy's energy scale (~2 meV) is the geometric mean of the Planck clock and the dial clock -> a PARTICLE-sized clock
  (~1e-13 s). Nearest real particle clocks: neutrinos (measured splittings 8.6 and 50 meV). Literature: mass-varying-neutrino
  dark energy (Fardon, Nelson & Weiner 2004) ties 'why now' to neutrinos turning slow. Not tested here; our 2.24 meV neutrino
  number is circular (derived from dark energy) and must not be used as evidence.

## Iteration 77 (Oct 4 2026): neutrinos as dark energy's clock -- light_cone_model/PREREG_77.md, iter77_neutrino_clock.*
- N1 MISS: measured-scale neutrinos slow down far too early (8.65 meV: 113-259 Myr; 50 meV: 8-18 Myr) vs onset 7.5 Gyr.
- N2: only the unmeasured lightest neutrino could slow down 'now': m1 = 0.40-0.88 meV (a FIT). Testable side-effects: normal
  ordering required (inverted gives ~102 meV vs bound 64 -> excluded); sum 59.2-59.7 meV vs 58.8 for m1 = 0 -> not measurable today.
- N3 FAIL: 2.24 meV vs 8.65 (x3.9) and 50.1 (x22). N4: neutrinos are 0.14% of the total, 487 x below dark energy -> cannot BE it.
- Verdict: the neutrino clock does not explain 'now' with measured numbers; it survives only as a fit of an unmeasured mass.
  Future test: JUNO mass ordering (inverted would kill it). Next: stars/black holes (idea 3).

## Iteration 78 (Oct 4 2026): stars / black holes as dark energy's clock -- stars_clock/
- Measured star-formation history (Madau & Dickinson 2014), shape only. S1 (dark energy follows stellar mass): +60 / +72 / +49 vs
  Lambda -> EXCLUDED. S2 (coupled black holes, Farrah et al. 2023): -2.2 / -1.9 / -2.3 -> Lambda-like, survives, not supported.
- Claim 1 still better than S2 by 3-5. 'Why now' via black holes survives only in its 'mostly built by z ~ 2' form; contested
  independently; amount untested.

## Discussion (Oct 4 2026, Coalesce): why does a constant need a 'now'? how do we know it pushes?
- Agreed: a true constant has no 'now'. The 'why now' puzzle is about MATTER thinning (by a^3) past a fixed level; with iteration 76
  it reduces to the size question. Treat 'why now' as part of 'why this size' from here on (no separate hunt).
- Push vs pull: what is measured is the expansion history (supernova distances, BAO ruler, CMB geometry) and slowed structure
  growth; the switch from slowing to speeding up near z ~ 0.7 is seen directly. 'Repulsion' is the GR reading: gravity's source is
  rho + 3p/c^2; for p = -rho c^2 it is -2 rho -> pushes. In the Light-Cone Model this follows from L5 (SR: vacuum energy looks the
  same to every observer -> p = -rho) -- SR explains WHY it pushes.
- 'Some other effect' alternatives: dimming by dust (excluded: no colour change, brightening seen beyond z ~ 1), we live in a giant
  void (excluded by CMB/kSZ and BAO), gravity modified on large scales (alive; Claim 1 itself is of this type), backreaction /
  'timescape' from lumpiness (minority view, contested; testable with our pipeline).

## Thought experiment (Oct 4 2026, Coalesce): a universe with neither mass nor dark energy
- It is the empty light cone (Milne) = flat space-time of SR seen by observers fleeing one event. No gravity, coasting a = c t.
- Without anything in it, 'expansion' is not a property of space: it is only how imaginary observers move. Expansion needs content.
- No clocks (clocks need mass), no rulers, no event horizon -> no horizon glow, no information limit. The quantum rule
  rho = hbar c/(2 l^2 L^2) with L -> infinity gives rho -> 0: consistent -- dark energy and horizons appear together.
- Tension: quantum fields say empty space is never empty (vacuum fluctuations); a truly empty universe needs vacuum energy exactly
  zero -- which is the cosmological-constant problem restated. D0 (defined at aH = c) is a reference value of a state that never occurs.
- Speculative link (labelled): Penrose's conformal cyclic picture uses a massless, scale-free far future as the next Bang.

## Iteration 79 (Oct 4 2026): what does a horizon cost? -- horizon_cost/PREREG_79.md, iter79_horizon_cost.*
- Step 1: black-hole cost 0.74x (event horizon) / 1.46x (Hubble radius); quantum rule (l = 1.64 l_P) 1.16x / 2.28x; horizon glow
  ~1e-125x (fails utterly). But the 'hits' are CIRCULAR: Einstein's equation fixes total density x (Hubble radius)^2 for any
  contents; the horizon is set by the contents. Horizon rules explain the 1e-122 ratio as (Planck length / horizon)^2, nothing more.
- Step 2 (outside clock): star lifetime from particle constants alone (Carr-Rees) 0.68 Gyr -> 670x measured (expected 50-300: worse);
  Sun's measured 10 Gyr -> 3.1x (edge of expected 1-3). Dicke-type observer argument: shrinks the 1e123 mismatch to ~3-700 but
  depends on unknown O(1) stellar factors and on choosing a Sun-like star. Not a mechanism.
- Net: the size of dark energy = (horizon in Planck lengths)^-2; the horizon size ~ when observers exist ~ star lifetimes. The open
  core is why dark energy stays CONSTANT at that level instead of tracking the horizon (tracking shapes are excluded: iteration 71).

## GOAL-POST RESET (Oct 4 2026, Coalesce): stop reframing; answer the original question
Original question: what is the SIZE of dark energy, derived rather than measured?
Answer as of iteration 79 (honest bottom line):
- NOT derived from first principles by this project.
- Measured: 5.85e-27 kg/m^3 (0.685 x critical; energy scale 2.24 meV).
- Explained: the 1e-122 ratio = (Planck length / horizon)^2 -- but the horizon is set by the contents (circular).
- Best non-circular estimate: horizon = c x star lifetime -> 3.1x measured (Sun's lifetime; an observer choice) or 670x (particle
  constants only). Same status as Weinberg's 1987 observer argument; no mechanism.
- 'Why now' is part of this same number (iteration 76), not a separate goal.
Rule from here: a new sub-question is opened ONLY if it produces a number that can be compared with the measured size.

## Iteration 80 (Oct 4 2026): size from stellar physics, no cosmological data -- horizon_cost/PREREG_80.md, iter80_stellar_size.*
- Sun's lifetime from fusion efficiency (0.0071) and its measured mass/luminosity: 10.5 Gyr. The old 670x is explained: an
  electron-scattering-only Sun is 15.8x too bright (atomic absorption dims real stars).
- Predicted dark energy = 0.17x - 6.9x measured across star masses 0.8-1.2 M_sun and three standard links; Sun + 'equals matter
  when observers live' = 0.96x (not counted as a prediction: links estimated before registering).
- FINAL ANSWER to the size question: dark energy's size follows, to within a factor of a few, from when Sun-like stars let
  observers exist (lab + stellar physics only). Observer argument (Weinberg-type), not a mechanism. Size question CLOSED at this status.

## Iteration 81 (Oct 4 2026): open curvature (Light-Cone Model P1) -- light_cone_model/curvature/
- Omega_k = +0.0021-0.0022 +/- 0.0013 with Claim 1 (1.7 sigma), +0.0025 +/- 0.0012 with constant (2.0-2.1 sigma), all three SN sets.
- P1 PASSES its pre-set rule; not a detection. Claim 1 stays ahead of the constant with curvature free (-4.1 / -5.7 / -5.7).
- Curvature radius implied: a0 = c/(H0 sqrt(Ok)) ~ 95 Gpc (76-128 Gpc range from G0c).

## Exercise (Oct 4 2026, Coalesce): IF the data confirm the Light-Cone equation, what does it do for quantum problems?
Strong implications (follow from the equation):
- Vacuum-energy (1e120) problem: dark energy is not a constant vacuum energy -> zero-point energy must NOT gravitate (unimodular-type
  gravity: vacuum energy drops out, the leftover is an integration constant + the fading term). Rules out 'fine cancellation' fixes.
- Problem of time: the equation carries a physical cosmic clock (tau, the 'now' surfaces) -> quantum gravity gets a real time
  variable (cf. Unruh 1989 unimodular time; khronometric / Horava-type theories). Implies a preferred frame at cosmic scale; lab
  effects ~ hbar H0 = 1.4e-33 eV (unobservable). Must respect gravitational waves = light speed (GW170817, 1e-15): f(K) terms
  only touch the scalar sector -> expected safe, NOT yet checked here.
- De Sitter puzzles: fading -> horizon grows, its temperature (2e-30 K today) falls to zero, information capacity unbounded ->
  no eternal fixed-temperature horizon -> Boltzmann-brain / recurrence problems of a constant Lambda disappear.
Weak: smallest length 1.64 l_P from far-future consistency (conflicts with black-hole 2 l_P in our rule).
None: particle masses / hierarchy, measurement problem, initial singularity content (L1 removes the 'point', not the hot dense state).

## Course check (Oct 4 2026, Coalesce): 'I thought we were working towards quantum gravity'
- Honest: the Light-Cone equation is CLASSICAL (GR + one term). It is the large-scale limit a quantum-gravity theory must reproduce
  (like Kepler before Newton), not quantum gravity itself.
- QG scorecard: vacuum energy (partial: must not gravitate), time (partial: cosmic clock), smallest length (unpinned: 1.64 vs 2 l_P),
  black-hole microstates / singularities / quantum of gravity (not addressed).
- Bridge candidate that keeps the light-cone idea: causal sets (space-time = random events linked ONLY by light-cone order;
  Sorkin's Lambda ~ 1/sqrt(N)). Our iter66 found the light (4-volume) tally worse than Claim 1 by 16-21. Reintroducing any
  discreteness is Coalesce's decision (grid was set aside on request).

## Iteration 82 (Oct 4 2026): dark energy slice by slice -- slices/
- Measured rho_DE/rho_DE(0): 1.07-1.15 (z 0.4), 1.13-1.20 (z 0.8), 0.71-0.77 (z 1.4), ~0.7 +/- 0.37 (z 2.5).
- Constant pattern ~2 sigma off (chi2 10-11 / 4); Claim 1 consistent (4.7-7.0 / 4). Same SHAPE as Claim 1 (rise, peak at the
  acceleration onset, fade), ~2-3 x larger swing.
- QG target: the micro theory must make dark energy RESPOND to the cosmic now, more strongly than beta = 1/2 (response strength is a
  number a micro theory must output).

## Iteration 83 (Oct 4 2026): response strength + anomaly review -- response/
- beta = 0.58 +/- 0.25 (Pantheon+), 0.63 +/- 0.23 (DES), 1.19 +/- 0.38 (Union3); constant off by 2.4-3.2 sigma; Claim 1 (1/2) fits
  two sets almost exactly. QG target number: beta ~ 0.6.
- Anomalies: explains phantom crossing (by construction); worsens H0 (66-67 vs 68.5) and S8 (+2-4%); ages fine; neutrino mass not
  testable here; no effect on JWST early galaxies.

## Iteration 84 (Oct 4 2026): causal-set blocks vs measured response -- causal_sets/
- Block size ~ a^s: s = 0.91 +/- 0.15 / 0.94 +/- 0.14 / 1.01 +/- 0.18. Causal-set fixed density (s = 0) excluded at 5.4-6.7 sigma.
- QG implication: building blocks must stretch with space, fixed in number since the start, defining the cosmic rest frame --
  i.e. the stretching-grid behaviour, not Lorentz-invariant sprinkling. (Only for the sqrt-tally mechanism.)

## Elastic grid (Oct 4 2026, Coalesce: expansion -> tension -> elastic blocks; grid attributes only, NOT the book) -- elastic_grid/
- Tension of space = 5.3e-10 Pa (5e-15 atm). For w = -1, tension = energy density -> transverse waves at exactly c (relativistic membrane).
- Claim 1's small departures (tension/energy 0.925-1.033) would change such waves' speed by 2-4%: excluded by GW170817 (1e-15) by ~1e13
  -> gravitational waves are NOT waves of the dark-energy medium; the blocks must be incompressible / non-ringing (consistent with
  iteration 48's VCDM class).
- Behaviour: tension builds when stretching slows, relaxes when it speeds up (self-regulating).

## Iteration 85 (Oct 4 2026): block size from the tally rule -- elastic_grid/PREREG_85.md, iter85_block_size.*
- Rule rho = kappa (hbar c/l^4) sqrt(N) (only form whose time behaviour is right with stretching blocks and a constant prefactor).
- kappa = 1 or 1/2 -> blocks 17-20 cm: EXCLUDED (window 4.3e-32 .. 5.7e-28 m) by ~27 orders.
- Blocks inside the window need kappa = 3.6e-120 (top) .. 1e-138 (bottom); Planck-size blocks need 4e-154. The size problem returns
  as a tiny prefactor. Expectations met.
- Verdict: the elastic stretching-block tally explains the SHAPE (beta = 1/2, rise-and-fade, phantom crossing) but NOT the block size
  or dark energy's size without a new tiny number. Consistent with iteration 80 (size observer-set). Block size remains unpinned.

## Iteration 86 (Oct 4 2026): grid with everything learned -- cell HISTORY clue -- elastic_grid/PREREG_86.md, iter86_grid_history.*
- Planck-sized cells born at the Planck time, only stretched: 2.5 mm today; kappa needed 2.9e-9 (vs 1e-120 for window-sized cells);
  28.7 x dark energy's own length (0.088 mm). Born at reheating (1e15 GeV): 0.2 micrometres, kappa 1e-27. Born at electroweak:
  2.8e-20 m, kappa 1e-85. (My expectation for electroweak was backwards: later birth = less stretch = smaller.)
- All are excluded if LIGHT sees the cells (x5e7 to x4e24 over the photon limit) -> light must not see the grid (two-sector).
- With inflation before birth: 3e23 m -> Planck birth requires no inflation before it.
- Same problem as before: a small number remains (2.9e-9 at best). Different clue: the grid's history shrinks the gap from 1e-120
  to 1e-9 and lands near the millimetre scale, where dark energy's own length (0.09 mm) and lab short-range gravity tests
  (Eot-Wash, to 0.052 mm) live. Flagged: 3 birth choices, several scales -> possible coincidence; not evidence.

## Iteration 87 (Oct 4 2026): mm tension cells vs lab short-range gravity -- elastic_grid/PREREG_87.md, iter87_lab_gravity.*
- Data: Eot-Wash (Lee et al. 2020): Newton holds 52 um - 3 mm; alpha = 1 Yukawa with range > 38.6 um excluded; no deviation.
- V1 (tension field only on the grid, our picture): effect <= 3e-31 of gravity -> NULL prediction; consistent, NOT tested by this data.
- V2 (gravity itself on the grid): 2.5 mm cells EXCLUDED (x66 too big). Gravity's cells <= 38.6 um -> Planck-sized birth at T <= 1.9e17 GeV.
- Correction to my iteration-86 claim that lab tests could 'confirm or kill' the mm clue: they kill only the gravity-on-grid variant;
  the two-sector variant is invisible to them.

## Question (Oct 4 2026, Coalesce): what does space-time look like when light and an electron 'create mass'? -- particle_spacetime/
- Correction: electron + photon only scatter (Compton); mass is CREATED when light turns into an electron-positron pair (two photons,
  or a photon near a nucleus; >= 1.022 MeV; seen directly at RHIC/STAR 2021, SLAC E144 1997).
- Bending of space-time during pair creation: ~3.5e-45 (G m_e^2 / hbar c scale) -> flat to 45 decimal places; LIGO short by 3e23;
  smallest mass whose gravity was measured (90 mg) is 5e25 x heavier. The event is 1.5e-10 of a 2.5 mm cell, 2.4e22 Planck lengths.

## Idea (Oct 4 2026, Coalesce): count free electrons along light paths to weigh what light passes through
- Already done in practice (via the electrons' ELECTRIC effect on light, not their gravity):
  * Fast radio bursts: delay by free electrons (dispersion measure) -> census of ordinary matter between galaxies (Macquart et al.
    2020, Nature 581, 391: matches the Big-Bang amount; Connor et al. 2025 Nat. Astron.: most baryons in the cosmic web).
  * CMB: scattering off free electrons since reionisation (Planck optical depth ~0.054).
  * Light making matter in space: TeV gamma rays from distant galaxies turn into electron-positron pairs on starlight; the missing
    gamma rays measure all starlight ever made (Fermi-LAT 2018, Science 362, 1031).
  * Gravity of everything along the path: weak lensing distortions.
- Model link: fading dark energy changes the FRB delay-vs-distance relation by < 1% -> needs thousands of localised FRBs (future).

## Question (Oct 4 2026, Coalesce): what happens to the building block(s) at the point where matter is created?
- Standard physics: gravity responds to ENERGY; the photons' energy already bent space-time before the pair existed. Creation
  converts motion-energy into rest-energy at the same total -> no new gravity appears; only its spread changes (light at c ->
  slower particles).
- Elastic-grid picture (two-sector, measured attributes): no new block is made (s ~ 1), the block's tension is not drained
  (no leakage, iteration 48), the event fits inside one block (1.5e-10 of a 2.5 mm cell) -> the block is unchanged.
- Only possible contact: Claim 2 / iteration 49 -- the electron's mass may be READ from the local tension (scalar coupling). Then the
  block sets the 'price' (2 m_e c^2 = 1.022 MeV today; ~0.7% higher before z ~ 100 if Claim 2 holds) but is not changed by paying it
  (the tension does not propagate, so no ripple spreads).

## Remark (Oct 4 2026, Coalesce): 'so gravity is already quantum in a sense'
- Established: gravity acts on quantum matter (neutron interference COW 1975; neutrons in quantised bounce levels, Nesvizhevsky 2002)
  and responds to quantum energy (pair creation conserves the energy gravity sees).
- Not established: gravity ITSELF quantum (space-time in superposition, gravitons). Proposed tests: gravity-induced entanglement
  of two masses (Bose et al.; Marletto & Vedral 2017); single-graviton detection schemes (Tobar et al. 2024).
- Our picture: geometry (gravity) responds to energy; the quantum fingerprint at cosmic scale is the sqrt-N tally in the tension
  sector (beta ~ 1/2 measured as 0.6). So: quantum enters through the blocks' tally, not (yet) through gravity's own waves.

## Idea (Oct 4 2026, Coalesce): gravity as a dimension, where the smallest (Planck) scale meets at the centre of any mass
- Established version: for slow objects gravity is almost entirely the warping of the TIME dimension (clocks run slower deeper
  down; things fall toward slower time). Earth's centre: pull is zero but time is slowest; uniform-Earth estimate 3.5e-10 slower
  -> ~1.6 yr younger over 4.5 Gyr (realistic density ~2.5 yr, Uggerhoj et al. 2016).
- Planck scale at the centre: curvature at Earth's centre ~1e-23 /m^2 (radius 3e11 m) -> 2e46 x above the Planck length. Planck
  curvature is reached only inside black holes (and at the Big Bang) -- where quantum gravity must take over.
- Extra-dimension versions (gravity leaking into a hidden dimension; explains its weakness): tested. Eot-Wash 2020: any large extra
  dimension < 30 micrometres; GW170817: gravitational waves weaken with distance exactly as in 3 space dimensions (no leakage over
  ~40 Mpc; Pardo et al. 2018); LHC: no micro black holes.
- Our picture: gravity = geometry (incl. time warping), not on the tension grid; blocks don't converge at mass centres.

## Thought experiment (Oct 4 2026, Coalesce): drop a galaxy into a dark-energy patch
- Dark energy is uniform -- every galaxy already sits in it. Its push vs the Milky Way's pull at the Sun's orbit: 3.8e-6; at
  Earth's orbit vs the Sun: 8e-23. Zero-gravity radius of the Milky Way (1.5e12 Msun): 1.3 Mpc -- inside it gravity wins,
  outside dark energy wins (cf. Local Group 'zero-gravity surface', Chernin et al.).
- To tear the Milky Way apart dark energy would need ~1400 x today's density (inner regions: far more). Fading dark energy never
  gets there (no Big Rip); a phantom constant w < -1 forever would.
- Model consistency point: Claim 1 reads the COSMIC expansion rate. Inside a galaxy the local expansion is zero, so a local
  reading would make (aH)^(-1/2) blow up -- the law must use the cosmic (averaged) 'now', as iteration 48 required.

## Idea (Oct 4 2026, Coalesce): dark energy as the universe's stress relief -- pushes masses apart where tension is extreme
- GLOBAL version = what the data already measure: matter's pull slows the stretching -> tension builds -> dark energy rises -> pushes
  -> stretching speeds up -> tension relaxes -> dark energy fades. This is Claim 1 (beta = 1/2; measured 0.58-0.63), the
  rise-peak-fade slices (iteration 82) and the phantom crossing. Supported at ~2-3 sigma.
- LOCAL version (stronger push where mass concentrates) = excluded: dark energy following stellar mass +49..+72 in chi2 (iteration 78);
  no extra push in the Solar System (Cassini gamma - 1 ~ 2e-5; lunar laser ranging), cluster lensing masses agree with gas/dynamics.
- So: stress relief happens for the universe as a whole (cosmic average), not region by region.

## Predictions registered (Oct 4 2026) -- predictions/stress_relief_predictions.*
- Signature (any beta): w crosses -1 at EXACTLY the redshift where acceleration begins, and dark energy peaks there (z ~ 0.67-0.71).
- beta 0.35 / 0.5 / 0.85: w today -0.94 / -0.91 / -0.85; peak +5 / +7 / +13% above today; w(z=1) -1.02 / -1.03 / -1.04.
- Open curvature +0.002; no Big Rip; GW at c with two polarisations (passed); no extra push near masses.
- Redshift drift (ELT, 20 yr): Claim 1 vs constant differ by ~0.3 cm/s at z = 1 -- too small for the planned precision (honest null).

## Iteration 88 (Oct 4 2026): signature test -- does the w = -1 flip coincide with acceleration onset? -- signature_test/
- CPL posterior: flip at z_w = 0.38-0.46, acceleration onset z_q = 0.72-0.76; Delta = -0.28 to -0.35; P(Delta > 0) = 1-4.5%.
- Full-likelihood cost of forcing coincidence (beta law vs CPL): 1.6-3.0 in chi2 for one fewer number (~1.3-1.7 sigma).
- Verdict: not confirmed; mild tension (~2 sigma, shape-dependent). The model's sharpest prediction is now the one to watch.

## Question (Oct 4 2026, Coalesce): where would the signature appear? (cf. Milky Way merger 'ripples')
- Merger features are DARK MATTER / gravity: Gaia-Enceladus merger (Helmi et al. 2018), LMC's dark-matter wake in the halo
  (Conroy et al. 2021). Dark energy cannot make local ripples (push 4e-6 of the Galaxy's pull; uniform).
- The signature lives in TIME, i.e. at a DISTANCE shell: acceleration onset z ~ 0.72 (light travel 6.6 Gyr, comoving 2.65 Gpc);
  CPL flip z ~ 0.38-0.46 (4.3-4.8 Gyr, ~1.5-1.8 Gpc). Decisive shell: z ~ 0.3-1.0 (3.5-8 Gyr), every direction.
- Data covering it: DESI (LRG/ELG BAO z 0.4-1.1), Euclid, Rubin LSST supernovae (tens of thousands), future localised FRBs.

## STATUS SNAPSHOT: quantum gravity (Oct 4 2026, after iteration 88)
Micro picture (data-backed attributes): fixed number of elastic building blocks that stretch with space (s = 0.91-1.01; fixed-size /
new-block version excluded 5.4-6.7 sigma); their tension = dark energy (5.3e-10 Pa); dark energy = sqrt-tally of blocks across the
Hubble radius, response beta = 1/2 predicted, 0.58-0.63 measured (2 of 3 SN sets); blocks do not ring (GW at c); gravity and light
do not live on the blocks; the law reads the cosmic average 'now'; blocks define the cosmic rest frame.
Not explained: block size / dark energy's absolute size (needs a tiny number: 1e-120 for window-sized blocks, 3e-9 if Planck-born);
black-hole entropy, singularities, the quantum of gravity, why the electron's mass would read the tension.
Live tests: signature (flip at acceleration onset) currently ~2 sigma against in CPL (iteration 88); Omega_k > 0 at 1.7-2 sigma;
beta ~ 0.6 vs constant at 2.4-3.2 sigma. Deciders: DESI DR3 / Euclid / Rubin, CMB-S4.

## Question (Oct 4 2026, Coalesce): future risk of the grid breaking? more matter -> more dark energy?
- In the law, matter slows the stretching -> tension builds; as matter thins the stretching speeds up -> tension relaxes. So yes:
  more matter (relative) -> more dark energy; less -> less (globally, via the expansion rate).
- Future (beta = 1/2): tension 5.3e-10 Pa today -> 4.4e-10 (+10 Gyr), 2.2e-10 (+50), 1.2e-10 (+100), 1.2e-11 (+500); matter/dark
  energy 0.45 -> 1e-5 (+100 Gyr). Stress FALLS while stretching continues -> no Big Rip, lowest-risk of the options
  (constant: tension fixed forever; phantom: tension rises -> rip).
- Blocks keep stretching (x52 in 100 Gyr) at falling tension: no yield point reached in this law. (Unrelated standard-physics
  'break': Higgs vacuum metastability, lifetime far beyond the age of the universe.)

## Clue from existing fits (Oct 4 2026): which DIMENSION is the block tally? -- response/tally_dimension.txt
- sqrt of a count of blocks across the horizon in d dimensions gives beta = d/2: line d=1 -> 1/2, area d=2 -> 1, volume d=3 -> 3/2.
- chi2 above best (Pantheon+ / DES / Union3): line +0.1/+0.3/+3.4; area +2.9/+2.5/+0.2; volume +13.4/+13.8/+0.7.
- Line (1D) preferred by two sets; area (holographic-style) mildly disfavoured there (~1.6 sigma); volume excluded there (~3.7 sigma)
  but allowed by Union3. QG question with a number: why would the universe tally its blocks along a LINE?

## Question (Oct 4 2026, Coalesce): smallest amount of time ('time = snapshot')
- Planck time sqrt(hbar G/c^5) = 5.4e-44 s (theory). Shortest measured interval ~2.5e-19 s (247 zeptoseconds, 2020). Any fundamental
  'tick' bounded below ~1e-33 s by atomic-clock analysis (2020); GRB photon timing tests time/space graininess near the Planck scale.
- Counting along TIME, checked against existing results: ticks since the Bang (clock tally) EXCLUDED (iteration 66: +60..+98);
  fixed-size ticks within one Hubble time = fixed-size-block law EXCLUDED (iteration 84, 5-7 sigma); STRETCHING ticks counted over the
  current Hubble time = exactly our law (blocks stretch in time as in space). So a time-count works only with stretching ticks and
  a 'current window' -- consistent, no new prediction.
- If Planck-born and stretched, a tension-cell tick today ~8e-12 s (2.5 mm / c) -- felt only by the tension field.

## Question (Oct 4 2026, Coalesce): how long does it take a photon and a free electron to interact?
- A free electron cannot swallow a photon (energy + momentum can't both balance); it scatters it (Compton) or absorbs it only near
  a nucleus/atom.
- Basic clock of the electron-light interaction: Compton time hbar/(m_e c^2) = 1.3e-21 s (set by the electron's mass).
  Measured: light crossing H2 takes 247 zeptoseconds (2020); photo-emission from atoms takes tens of attoseconds (attosecond physics,
  Nobel 2023); visible-light period ~2e-15 s.
- Link to gravity: Compton time = 2.4e22 Planck ticks; (Planck tick / Compton time)^2 = 1.75e-45 = G m_e^2/(hbar c) -- the same tiny
  number as the space-time bending of pair creation. Gravity is weak at particle scale because the electron's clock is 2.4e22 x
  slower than the Planck clock.

## What the clock mismatch means for quantum gravity (Oct 4 2026)
- Strength of quantum-gravity effects in a process ~ (Planck tick / process tick)^2: electron 1.75e-45, proton ~6e-39. They become
  order one only when the process clock nears the Planck tick (~1e19 GeV): black holes, the Big Bang.
- Only three ways to see quantum gravity: (1) reach Planck energies (impossible in labs), (2) accumulate over huge numbers --
  cosmic distances (our sqrt-N tally across ~1e60 Planck lengths is exactly this) or many particles (entanglement experiments),
  (3) black holes / early universe.
- Supports the two-sector picture (particles too out of step with the blocks to feel them). Does not explain the size of the
  mismatch itself (m_Planck/m_e = 2.4e22: the hierarchy problem, open everywhere).

## Iteration 89 (Oct 4 2026): building blocks vs black-hole entropy -- black_hole_blocks/
- Solar-mass black hole: S = 1.05e77. Stretching tension blocks carry 1.2e13 (2.5 mm) or 2.3e62 (window top): short by 9e63 / 4e14.
  -> the tension grid is NOT what black-hole entropy counts (expected).
- Black-hole entropy needs NON-stretching grains of 1.67 l_P (one bit each) or 2 l_P (one nat). -> TWO kinds of building blocks:
  Planck-size, frame-free grains of geometry (area count -> black holes) and stretching tension cells (line count -> dark energy).
  Consistent with the two-sector picture and the tally-dimension clue.
- Curiosity flagged in advance, not evidence: one-bit grain 1.665 l_P vs far-future value 1.637 l_P (3% in l^2).

## Question (Oct 4 2026, Coalesce): couldn't our building blocks be Planck size?
- Stretching tension cells can't be Planck size TODAY unless born very late: they were smaller in the past (fixed number, stretching),
  and nothing is smaller than Planck. Born Planck-size at z = 3 -> 6.5e-35 m today; at recombination -> 1.8e-32 m; at the Planck time
  -> 2.5 mm. (Late birth makes the size problem worse: kappa ~1e-150.)
- Cleaner reading (one kind of block): the FUNDAMENTAL grains are Planck size and fixed (new grains as space grows, Lorentz-friendly,
  carry black-hole area entropy); the dark-energy tally counts COMOVING PATCHES fixed at birth (each patch = many grains; Planck-time
  patches are 2.5 mm today and hold ~4e96 grains). Iteration 84 constrains what is TALLIED (comoving), not the grains. Consistent with
  iterations 84 and 89; an interpretation, no new prediction; the patch-size / kappa problem remains.

## Question (Oct 4 2026, Coalesce): 3 dimensions or a line?
- The grains fill 3-D space (plus time). Different questions count them in different dimensions: black-hole entropy counts grains on
  the 2-D horizon surface; dark energy counts patches along a 1-D line (preferred ~1.6 sigma over area in 2 of 3 SN sets; volume
  disfavoured ~3.7 sigma there; Union3 allows all).
- Natural reading of the line: the number of patches a light signal crosses in ONE expansion time (comoving Hubble radius / patch
  size) -- a 1-D path through 3-D space. Differs from the excluded 'light since the start' tally (iteration 66) by using the current
  window only.

## Question (Oct 4 2026, Coalesce): how long to cross one Planck length?
- At light speed: exactly one Planck time (5.4e-44 s) -- by definition, l_P / t_P = c. Light = one grain per tick; nothing faster.
- Slower things take more ticks per grain: glass light 1.5; electron in hydrogen 137 (= 1/alpha); Earth's orbit 1e4; walking 2e8.
- Consequence: the line count (grains across the Hubble radius) and the time count (ticks in one expansion time) are the SAME number
  (8.5e60) -- c ties space-grains to time-ticks. Light 'slowed' in glass is still one grain per tick between atoms; the delay comes
  from interactions with electrons.
- Caution: a rigid lattice would make c depend on direction/energy; GRB photon timing shows none near the Planck scale -> grains must
  be random (Lorentz-friendly), not a regular grid.

## Questions (Oct 4 2026, Coalesce): how long before light started? together or separately? link to speeding up?
- Light in stages: before ~1e-12 s there is no separate photon (electroweak unified; ALL particles massless, everything moves one
  grain per tick); photon distinct at ~1e-12 s (~2e31 Planck ticks); trapped in plasma until 380,000 yr (~2e56 ticks), then free (CMB).
- Expansion is not a speed through space: light always does one grain per tick locally; expansion = more grains (or bigger patches)
  between things. Early expansion DECELERATED; dark energy took over only at 7.5 Gyr.
- 'Space ran ahead of light' early on = inflation (an early dark-energy-like accelerating phase, typically ~1e-36..1e-32 s); it
  explains why CMB regions far beyond each other's light reach have the same temperature (horizon problem: without it, regions
  more than ~2 degrees apart never exchanged light). Grain picture: dark-energy patches must be marked out AFTER inflation (iter. 86).

## STATUS DELTA: quantum gravity (Oct 4 2026, after iteration 89 + discussion)
- One kind of fundamental block: random Planck grains (~1.7 l_P, one bit each) filling 3-D space, new grains as space grows;
  light = one grain per tick (c is the grain/tick conversion); randomness keeps c the same for all directions/energies (GRB tests).
- Two counts: AREA of grains -> black-hole entropy (iteration 89); LINE of comoving patches crossed by light in one expansion time
  -> dark energy, response 1/2 (measured ~0.6). Patches marked out after inflation; their size / the leftover small number open.
- Still open: why grains carry one bit; what marks out patches; dark energy's size; singularities; gravity's own quanta; the
  hierarchy (electron clock 2.4e22 Planck ticks). Signature prediction ~2 sigma against today.

## Question (Oct 4 2026, Coalesce): how many bits does a free electron have?
- Internal information: its spin = one qubit (1 bit when read). Charge, mass etc. are fixed (no information). Where it is / how it
  moves is extra, set by its situation, not by the electron itself.
- Upper limit (Bekenstein bound, energy m_e c^2 in its Compton size 3.9e-13 m): 2 pi / ln 2 = 9.1 bits.
- As a black hole of the same mass it would hold 3e-44 bits -> an electron is not a gravity object; its 'horizon' (1.4e-57 m) is far
  below the Planck length.
- Grain picture: its region spans ~2e44 grain-areas / ~3e66 grains, yet it carries ~1 bit -> matter is not built from the grains'
  bits (consistent with matter not living on the grid).

## Idea (Oct 4 2026, Coalesce): if a particle holds max ~9 bits, is a Planck grain ~9x smaller than a particle?
- Bekenstein maximum for ANY elementary particle or photon at its own quantum size is the same 2 pi/ln 2 = 9.1 bits (energy x size =
  hbar c always) -> the 9 does not depend on size, so it can't set the grain size. Electron size / grain size = 1.4e22, not 9.
- Where the 9 meets the grains: a Planck-mass particle (size = Planck length) is also a black hole of radius 2 l_P; its horizon holds
  ~18 one-bit grains (18 bits) vs its 9.1-bit maximum as a particle. So at the Planck scale a particle is 'a handful of grains'
  (9-18) -- Coalesce's intuition holds THERE, and only there; ordinary particles are 1e22 x larger than a grain.

## Question (Oct 4 2026, Coalesce): how can a Planck grain hold 1 bit while a whole electron holds at most 9.1?
- Information costs ENERGY: writing one bit in a region of size R costs at least ~hbar c ln2 / (2 pi R) (Bekenstein). At the
  electron's size that is 0.056 MeV per bit; the electron has 0.511 MeV -> 9.1 bits. Size sets the capacity, energy sets how much is
  actually written.
- The electron-size region's capacity (area law) is ~2.6e45 bits; filling it needs the energy of a black hole that size: 2.6e14 kg
  (a mountain) vs the electron's 9.1e-31 kg. Only black holes fill all their grains.
- Empty-space grains' bits are capacity, not content ('blank pages'); they show up as real entropy only at horizons.

## Framing (Oct 4 2026, Coalesce): information is SPENT energy
- Writing a bit spends energy (Bekenstein cost per bit; Landauer cost to erase). Grains = capacity; energy = budget; a black hole has
  spent enough to fill every grain on its surface.
- Ties to dark energy (interpretation, no new prediction): the sqrt-N tally reads naturally as the net random imbalance of N blank
  grain-bits along the horizon line (random nudges -> sqrt(N)), i.e. dark energy = the leftover statistical 'charge' of unspent capacity.

## Idea (Oct 4 2026, Coalesce): the Planck tick is a SNAPSHOT of space-time; space, time and c all tied to it
- c = one grain per frame (l_P / t_P): not free -- the frame rate times the grain size.
- Gravity's strength becomes the grain AREA: G = l_P^2 c^3 / hbar (black-hole entropy = area / 4 per grain-area) -> gravity is weak
  because grains are small.
- Limits: max frame rate 1.9e43 Hz; max energy per particle ~ Planck energy 1.2e19 GeV (highest cosmic ray 3.2e11 GeV, 4e7 below).
- Frames since the Bang: 8.1e60; 1/N^2 = 1.5e-122 vs dark energy / Planck density 1.1e-123 (factor ~0.07): dark energy ~ Planck
  density / (number of frames)^2. Known 'large-number' relation (equivalent to rho ~ H^2/G) -- suggestive, not a derivation.
- Test of 'frames': a global frame rate would make light's speed depend on energy. Fermi GRB 090510 excludes linear effects up to
  ~1.2 x Planck energy -> frames must be random (Lorentz-friendly), not a global strobe; or the effect quadratic (weaker bounds).

## Recap of the chain (Oct 4 2026, Coalesce) + a self-correction
Chain: black-hole entropy needs Planck-size blocks (iter. 89) -> Planck grains + comoving patches -> crossing one grain = one Planck
tick (c = grain/tick) -> one bit per grain (~1.67 l_P) -> particles max 9.1 bits -> information is spent energy -> snapshot picture
(G = grain area, frames, dark energy ~ Planck density / frames^2, frames must be random per GRB 090510).
What is NEW vs restated: restated = Planck-unit relations (c, G, frames, 1e-122); new = one grain counted two ways (area -> black
holes, line -> dark energy), line preferred by data, randomness forced by GRB data, patches-vs-grains reading.
SELF-CORRECTION: my 'dark energy = random imbalance of blank bits along a line' reading predicts DIFFERENT values along different
lines of sight (independent random sums differ by ~100%) -> dark energy would depend on direction. The expansion is the same in all
directions to about the percent level (supernova/BAO isotropy tests) -> that literal reading is excluded; the sqrt-N must be a
deterministic size rule over the whole horizon, not a per-direction random sum.

## Question (Oct 4 2026, Coalesce): must a block be exactly 1 Planck length on each side, or can it be bigger?
- What black holes fix is the INFORMATION DENSITY: one bit per 4 ln2 l_P^2 = 2.77 Planck areas -- not the grain size.
- Bits per grain = (l / l_P)^2 / 2.77: 1.67 l_P -> 1 bit (the minimum: smaller would need < 1 bit); 2 l_P -> 1.4; 10 l_P -> 36;
  1000 l_P -> 3.6e5; 5.7e-28 m -> 4e14. Bigger grains are allowed if each holds more bits.
- No cube shape needed: random grains have only an average volume; the horizon count only uses area per bit.
- Upper limits: the gamma-ray 5.7e-28 m bound applies only to graininess light can feel (regular lattices); random grains evade it.
  So: minimum ~1.67 l_P (one bit), maximum not fixed by current data.

## Question (Oct 5 2026, Coalesce): what is the 'empty space' between particles in an atom called?
- Hydrogen: proton 0.84 fm, atom 5.3e-11 m (63,000 x bigger); the nucleus fills 4e-15 of the volume.
- That space is the electron's ORBITAL ('electron cloud'): the electron is spread through it as a probability wave; plus the electric
  field holding it; plus quantum-vacuum activity, measured (Lamb shift: hydrogen levels shifted ~1 GHz by vacuum fluctuations; Casimir force).
- Grain picture: ~8e72 Planck grains in one hydrogen atom -- the 'stage'; the orbital is what plays on it.

## Question (Oct 5 2026, Coalesce): force of dark energy / dark matter on a single atom
- Dark energy across a hydrogen atom: push 1.7e-46 m/s^2 vs the electric pull on the electron 9e22 m/s^2 -> 2e-69. Dark energy
  contained in the atom: 3e-40 J vs binding 13.6 eV (2e-18 J) -> 1.5e-22. Atoms do not expand.
- Dark matter (local ~0.4 GeV/cm^3 = 7e-22 kg/m^3): inside an atom's volume ~4e-52 kg (3e-25 of a proton). Its only known effect on
  an atom is gravity at galaxy scale (helps keep the Sun -- and every atom with it -- in orbit, ~2e-10 m/s^2). No direct hit ever
  detected (LZ-type xenon detectors).

## Question (Oct 5 2026, Coalesce): is dark matter connected to dark energy?
- Standard cosmology: independent ingredients (no link). Three ways they COULD connect:
  1. Energy exchange (interacting dark sector): limited by data to a few % (this project: dark-matter constancy + Delta N_eff).
  2. One fluid playing both roles (unified dark fluid, e.g. Chaplygin gas): largely excluded by structure growth.
  3. Same underlying structure: theories with a preferred cosmic TIME (projectable Horava: 'dark matter as integration constant',
     Mukohyama 2009; mimetic gravity, Chamseddine & Mukhanov 2013) produce a dust that behaves like cold dark matter AUTOMATICALLY.
     Our model has exactly that cosmic clock (tau, K). The project's Khronon/AeST work (no_mond/, khronon_dynamics/) explored the
     same field giving MOND-like halos (clusters / Lyman-alpha problems).
- Grain reading (untested): the snapshot ordering of grains = the cosmic clock that gives dark energy's 'now' response; the same
  clock could carry a dust-like 'leftover' acting as dark matter. Test available: fit a dark-matter <-> dark-energy coupling.

## Iteration 90 (Oct 5 2026): dark matter <-> dark energy exchange -- dark_link/
- No exchange detected: xi = +0.07..+0.09 +/- 0.07-0.09 (constant baseline), -0.06..0.00 +/- 0.08-0.11 (Claim 1). 95% |xi| < ~0.2-0.25.
- With Claim 1 the data want no exchange at all (xi = 0 costs <= 0.4 in chi2). Predicted sign of mild preference was wrong.
- A link, if any, is via the shared cosmic clock (preferred-time 'dark matter as integration constant'), not energy flow.

## Question (Oct 5 2026, Coalesce): what do we know about antimatter? (+ correction: dark matter's structure is NOT known)
- Dark matter: only its gravity is known (5.4x ordinary matter; cold, clumps, barely interacts); its particle identity is unknown.
- Antimatter facts: predicted by Dirac 1928, positron found 1932; every particle has a partner with equal mass, opposite charge;
  meeting = annihilation into light. Antihydrogen made and trapped at CERN; its 1S-2S line equals hydrogen's to ~2e-12 (ALPHA 2018);
  antiproton charge/mass = proton's to 16 parts per trillion (BASE 2022); antihydrogen falls DOWN at ~normal g (ALPHA-g 2023).
  Everyday: PET scans; bananas emit positrons (potassium-40).
- The big puzzle: the universe kept ~1 extra matter particle per ~1.6 billion photons (baryon/photon 6.1e-10); known CP violation
  (kaons 1964, B mesons, hints in neutrinos) is far too small to explain it. No antimatter galaxies seen (no annihilation glow).
- Grain picture: antiparticles cross grains exactly like particles (CPT holds to ~1e-12 or better). Speculative link: making the
  imbalance needs a broken time-symmetry; our model's cosmic clock gives a preferred time direction -- but CPT tests are extremely
  tight, so any such effect must be tiny or confined to the early universe. Not tested.

## Idea (Oct 5 2026, Coalesce): is 'dark energy' pockets of free electrons repelling each other?
Checked with numbers -- excluded on four independent grounds:
1. Charge: electric repulsion beats gravity by 1.2e36 per particle pair, so only a net imbalance of ~1e-18 (one unbalanced
   electron per 1e18) would be needed -- but the universe is neutral far better than that (published CMB/isotropy limits on net
   charge per baryon ~1e-26 or smaller; also plasma screens any imbalance beyond ~50 km in intergalactic gas, Debye length).
2. Budget: free electrons are ~2e-5 of the universe's energy; dark energy is 0.685 -> short by ~30,000x.
3. Behaviour: electrons (charged or not) thin out as space grows and have POSITIVE pressure; acceleration needs negative pressure
   (w < -1/3) and a density that stays nearly constant.
4. Distribution: electrons are clumped in gas filaments (counted directly with fast radio bursts); dark energy is smooth and the
   same in voids and in every direction.

## Thought experiment (Oct 5 2026, Coalesce): is dark energy a container with space inside it?
- Remove everything but dark energy -> what remains is space-time with its own tension (de Sitter): yes, 'space-time and it'.
- But not a box around space: dark energy is IN every piece of space equally (a property of the fabric -- its tautness), no walls.
- Where it IS container-like: it gives every observer a horizon (5.4 Gpc for a constant; the fading version's horizon keeps growing).
  Each observer lives inside their own 'bubble' whose wall is set by dark energy; remove dark energy too and the walls vanish
  (empty light cone, no horizon -- earlier thought experiment). So: dark energy makes the container's WALLS, not its contents.

## The horizon as dark energy's container (Oct 5 2026) -- horizon_container/container.*
- Today: wall radius 5.10 Gpc (constant) / 6.22 Gpc (fading); only 4.6% / 8.5% of the volume we can SEE is still REACHABLE by a
  signal sent now. Wall holds 4.3e122 / 6.4e122 bits (one per grain-area), glows at ~2e-30 K.
- Future: constant -> wall frozen at 5.36 Gpc, 4.7e122 bits, fixed glow; fading -> wall keeps growing (10 Gpc at +50 Gyr, 22 Gpc at
  +200 Gyr), capacity grows (8e123 at +200 Gyr), glow cools. Either way galaxies leave: <1% of today's reachable galaxies remain
  reachable after ~50 Gyr (0.02% constant, 0.4% fading) -> the Local Group ends up alone in both.
- Synthesis: the wall's AREA count = the container's information capacity (black-hole rule); the LINE count across it = dark
  energy's response. The container is where both counts meet -- like a black hole turned inside out.

## Practical tests of the container picture (Oct 5 2026) -- horizon_container/PRACTICAL_TESTS.md
- Already passed: black-hole area law (LIGO GW150914, GW250114), analogue horizon glow (Steinhauer 2019), analogue expanding
  universes (BEC 2018/2022), isotropy, random-grain photon timing, gravity-wave speed/polarisations.
- Open: wall frozen vs growing (DESI DR3 / Euclid / Rubin), signature timing (~2 sigma tension), open curvature (~2 sigma).
- Untestable: the cosmic wall's own glow and total bits.

## Question (Oct 5 2026, Coalesce): do the only-dark-energy and only-matter universes end the same way?
- Same: both expand forever and thin out into cold, dark emptiness (no crunch unless matter-only space is CLOSED -- excluded by data).
- Different: dark energy -> SPEEDING UP, walls (horizons), every observer ends up alone on an island; constant: frozen wall, fixed
  faint glow; fading: wall keeps growing, glow cools to 0. Matter only -> SLOWING forever (flat) or coasting into the empty light
  cone (open, our curvature); NO horizon -- given time, everything comes into view; nothing is ever cut off.
- Our universe started like the matter one and is ending like the dark-energy one (islands), the fading version making the island's
  wall grow but not fast enough to keep other galaxies.

## Intuitive inferences from the two endings (Oct 5 2026)
1. Matter = connection (gravity ties things, nothing is ever cut off); dark energy = separation (it draws walls and makes islands).
2. Horizons -- and with them a cosmic temperature and an information limit per observer -- exist BECAUSE of dark energy; a
   matter-only universe has none. Dark energy is what divides the universe into finite 'rooms'.
3. Our history is a handover: a connection era (matter, slowing) -> a separation era (dark energy, speeding up), switching ~7.5 Gyr
   ago -- the stress-relief flip.
4. We live in a privileged window: far-future observers will see only their own merged galaxy -- no other galaxies, no expansion,
   CMB stretched beyond detection (Krauss & Scherrer 2007, 'the return of a static universe').
5. Fading vs constant: rooms whose walls keep moving out (fading) vs fixed rooms (constant); in both, the 'furniture' (other
   galaxies) leaves faster than the walls move.

## Iteration 91 (Oct 5 2026): extra light fading and the Hubble tension -- light_fading/
- eps (extra dimming) = 0.00 +/- 0.013-0.021 with Claim 1; -0.03..-0.05 +/- 0.013-0.021 with constant DE (slight brightening, the same
  signal fading dark energy absorbs). H0 stays 67.5-68.6 -> fading light cannot explain the Hubble tension (local 73).
- Photons are not lost on the way at the ~2-4% level (distance duality holds); CMB black-body spectrum also limits photon loss.

## Question (Oct 5 2026, Coalesce): what makes distant supernovae look slightly brighter (vs constant dark energy)?
- Size of the effect: eps -0.026..-0.046 = 0.04-0.07 magnitudes brighter at z ~ 1 (2-3% in distance).
- Candidates: (1) the expansion history really differs (fading dark energy -> distant objects truly a bit closer): removes it fully
  (eps ~ 0 with Claim 1); supported because DESI BAO + CMB WITHOUT supernovae also prefer evolving dark energy (~3 sigma).
  (2) supernova evolution (younger progenitors / host galaxies at high z; claimed strong age bias, Son et al. 2025, disputed).
  (3) calibration between different telescopes/surveys (0.02-0.05 mag is typical).
  (4) selection (only brighter far supernovae detected; corrected, imperfectly). (5) photon gain (exotic; CMB spectrum limits it).
- (1)-(4) are all of the right size (few hundredths of a magnitude) -> cannot be separated with supernovae alone; BAO is the
  independent check.

## Idea (Oct 5 2026, Coalesce): could the cooling horizon glow (from the dark-energy-only thought experiment) make supernovae brighter?
- Glow today 2.2e-30 K (4e-30 K at z ~ 1): energy density ~1e-134 J/m^3; whole-sky flux ~1e-126 W/m^2; typical wavelength ~50 Gpc
  (longer than the horizon itself). A z ~ 1 supernova delivers ~2e-18 W/m^2; the 4% excess is ~1e-19 W/m^2 -> the glow is ~1e107 x too
  weak, at the wrong wavelength, and spread over the whole sky rather than on the supernova. Excluded.
- The intuition survives in a different form: in our model the horizon glow COOLS as dark energy fades (consistent picture), and the
  universe's real cooling glow -- the CMB -- is measured to cool exactly as predicted (T = 2.725 K x (1+z), confirmed at high z).

## Clarification (Oct 5 2026, Coalesce): does the horizon glow mean light CAN cross the wall?
- No: the glow is produced AT the horizon (quantum effect, like Hawking radiation outside a black hole), it is purely thermal and
  carries no information about what lies beyond. Coalesce is right that the wall is not perfectly dark (it glows, ~2e-30 K).
- 'Unreachable' means: light emitted from beyond the wall FROM NOW ON never arrives; light those galaxies emitted long ago still
  arrives -- we keep seeing them, frozen and redshifting, while contact is already lost.
- The wall is observer-dependent (each observer has their own), not a physical barrier at a fixed place.

## Alignment (Oct 5 2026, Coalesce): does the EMPTY universe (no mass, no dark energy) glow?
- Our earlier result: no -- the empty light cone has no horizon for observers moving with it, hence no glow and no information limit.
- Glow appears exactly WHEN a horizon appears: dark-energy horizon (2e-30 K), black hole (solar mass: 6e-8 K), or an ACCELERATING
  observer in empty space (Unruh effect: 4e-20 K at 1 g). Quantum vacuum activity is present everywhere but is not a glow for a
  non-accelerating observer.
- So the glow is the signature OF a wall, not evidence against one.

## Insight (Oct 5 2026, Coalesce): 'accelerating creates a wave'
- Established physics agrees: accelerating charges radiate light (antennas, synchrotrons); accelerating masses radiate gravitational
  waves (LIGO); a mirror accelerated near light speed makes light out of empty space (dynamical Casimir effect, observed 2011 in a
  superconducting circuit, Wilson et al., Nature); an expanding/accelerating space creates particles (analogue BEC experiments).
- The horizon picture and the wave picture are two descriptions of the same thing: for a uniformly accelerating observer the
  Unruh glow and the radiation of accelerated charges match (Higuchi, Matsas & Sudarsky 1992).
- Cosmic version: the horizon glow is the 'wave' made by the ACCELERATION of the expansion (T ~ H); fading dark energy -> less
  acceleration -> weaker wave (cooling glow). Consistent with the stress-relief picture.

## Insight (Oct 5 2026, Coalesce): every accelerating particle, and mass creation itself, makes (tiny) waves
- Agreed by established physics. Charged particles: light (bremsstrahlung, synchrotron) at strength ~ alpha = 1/137 -- measured
  daily in detectors; a freshly created electron-positron pair radiates light as it flies apart (seen in particle detectors).
- Gravitational waves from the same events: strength ~ G m_e^2/(hbar c) = 1.75e-45 -- the same tiny number as before (Planck tick /
  electron tick, squared). Ratio gravity-waves / light-waves ~ 1e-43. Real but unmeasurable one by one.
- Summed over the whole hot early universe, such gravitational 'whispers' would form a cosmic graviton background (~1 K if gravitons
  were once in equilibrium) -- predicted, far beyond today's detectors.

## Idea (Oct 5 2026, Coalesce): dark energy = gravitational waves moving through space; space accelerates with or without dark energy
1. Gravitational waves as dark energy -- excluded: (a) budget: all gravitational waves together are limited to ~1e-6 of the critical
   density (early-universe radiation count / N_eff; direct: LIGO Omega_GW < ~2e-8 at ~25 Hz, pulsar-timing background ~1e-9);
   dark energy is 0.685 -> short by >~1e5. (b) sign: waves carry POSITIVE pressure (w = 1/3, like light) -> they slow expansion.
   (c) 'very long waves fake acceleration' (Kolb-Matarrese-Riotto 2005) was shown not to work (Hirata & Seljak 2005 and others).
2. 'Space accelerates by itself': half right. Einstein's equations allow a built-in term of space itself (Lambda as geometry, not a
   substance) -- same spirit as our 'fabric tension'. But it is NOT 'with or without': empty space only coasts; matter slows it;
   the measured past deceleration (before z ~ 0.7) shows the tendency was outweighed by matter until ~7.5 Gyr. 'Dark energy' is the
   name of that built-in tendency.

## Idea revisited (Oct 5 2026, Coalesce): dark energy = sag/slack where the blocks' tensile strength is lower
- As REGIONS ('sections'): not supported -- dark energy is the same in every direction and in voids vs crowded regions (percent level);
  no patches have been seen.
- As a material yield (tested before, iteration 22 stick-slip): prompt yielding at a fixed threshold -> constant dark energy (a cosmological
  constant; needs threshold strain ~3e-62, the size problem again); delayed yielding -> always above -1, never the observed flip;
  rate-dependent tolerance -> the fixed-size law, excluded 5-6 sigma.
- Where 'slack' DOES fit: in time, globally. The measured history (iteration 82; Claim 1) has tension PEAKING ~7 Gyr ago and RELAXING since
  (Claim 1 peak ~7% above today; slice data 13-20%). The universe is currently going slack -- but the remaining tension still pushes
  (acceleration continues), and slack never reverses the push in this law.

## Thought experiment (Oct 5 2026, Coalesce): you are a value in a spreadsheet cell; columns/rows behind you are widened
- Maps exactly onto cosmology: cells = comoving positions; widening = expansion. Every cell sees all others moving away, no centre.
- WIDENING existing columns (cells stretch, same count) = our measured law (s ~ 1); INSERTING new columns (new cells) = the
  fixed-size / causal-set version, excluded at 5-7 sigma (iteration 84). The spreadsheet picks the right one.
- Do you FEEL it? Widening elsewhere: no -- a value riding in its cell is in free fall (accelerometer reads 0); you SEE the others'
  recession speed grow (redshift drift). Only the stretching of your OWN cell is felt, as a tiny tidal push: 3e-36 m/s^2 across a
  person, 2e-29 across Earth, 2e-23 across the Solar System, 2e-15 across a galaxy -- always overwhelmed by the forces holding things together.

## Idea: dark energy as an EFFECT of something being added to space (not a substance)
- User framing: dark energy is the visible effect of something added to space (dark matter or other), not a feature/force of its own.
- Prior art: steady-state "creation field" (Hoyle) and matter-creation cosmologies (Prigogine; Lima et al. "CCDM"): continuously creating particles acts like negative pressure and can mimic acceleration.
- Already tested in this repo:
  - Adding new cells/blocks (inserting columns): excluded at 5-7 sigma (iteration 84, causal_sets/).
  - Energy flowing between dark matter and dark energy: none found, |xi| < ~0.2 (iteration 90, dark_link/).
- Still allowed: dark energy as a bookkeeping effect of the existing grid (Claim 1 counts patches; no new substance). That is our current model.
- No new number computed; no new test opened (goal-post rule).

## Idea: "we don't know what gravity is, so we add stuff" (dark matter and dark energy as patches on gravity)
- This is the modified-gravity position (MOND, Milgrom 1983; f(R) etc. for dark energy). Precedents both ways: Neptune (unseen mass, correct) vs Vulcan (unseen mass, wrong; GR fixed Mercury).
- Against "no dark matter": Bullet Cluster mass/gas offset, CMB third peak, clusters still short of mass under MOND.
- For MOND: tight baryonic Tully-Fisher and radial-acceleration relations.
- Dark energy: Lambda is allowed in Einstein's equation itself; many modified-gravity versions killed by GW170817 (gravity speed = light speed to ~1e-15).
- Known coincidence (not ours, flagged as such): MOND scale a0 ~ 1.2e-10 m/s^2 ~ cH0/2pi ~ 1.05e-10. Unexplained. No test opened (goal-post rule).

## Iteration 92 -- gaps of the dark-energy-free universe (no_dark_energy/)
- Without dark energy, gaps move rather than close: age (7-9 sigma short at measured H0) <-> H0 (needs 45) <-> CMB (curvature).
- Needs ~3x more matter than gravity finds; would over-grow structure ~30% (sigma8 1.07).
- LAW closes all gaps (combined delta chi2 -5 to -7 vs LCDM, 3 SN sets). Local H0 gap still unclosed.
- Expectation miss: OPEN universe vs Union3 SN only +12 (expected > 25).

## Iteration 93 -- bare universe: atoms + light + neutrinos, nothing dark (no_dark_energy/RESULT_93.md)
- Non-dark grid lessons (cells widen, no fading, constant G) change NOTHING in the expansion: all our grid's cosmology runs through dark energy.
- Bare universe gets atom count and age right; fails flatness (729 sigma), CMB spot size (~6x too small), BAO, SN shape (+10..+50), and grows lumps ~100x too little (no galaxies).
- All six pre-registered expectations met.

## Shelved: spreadsheet cells/rows analogy
- User: it was a thought experiment prompted by dark matter/dark energy talk; holds no value at the moment. Do not build on it.
- Unaffected: iteration 84's data result (fixed-size blocks excluded at 5.4-6.7 sigma) and iterations 92-93, none of which used the analogy.

## Iteration 94 -- one law for galaxies and clusters (Coalesce, voice session) -- unified_law/
Family 1 / MOND family. v_tot^2 = v_ord^2 + v_rand^2, v^4 legs with a0. Galaxy leg passes (148 km/s NGC 3198).
As written, k = random/ordered energy is self-inconsistent (k^2 = k) and undefined for Coma. Well-posed version (one kappa)
needs ~5x larger kappa for Coma than for the Fornax dwarf: FAILS, same cluster gap as before. Do not re-propose a random-motion
term in the v^4 family without a reason clusters differ from dwarf spheroidals (both are random-motion systems).

## Question (Coalesce): would measuring Coma from closer/farther change the cluster gap?
- Speeds (Doppler) do not depend on distance. Masses do: dynamical/lensing mass ~ d, star mass ~ d^2, X-ray gas mass ~ d^2.5.
- So only a distance ERROR matters, not where we stand. To close the x5.3 kappa gap (iteration 94), Coma would have to be 1.9x
  farther (~190 vs ~100 Mpc). Excluded: Coma distance known to ~5% by several methods. Zwicky's 1933 ratio was inflated because
  his H0 (558) made distances ~8x too small. No test opened.

## Iteration 95 -- cluster environment: Milky Way + Virgo, SPARC Ursa Major members (environment/)
- Virgo needs kappa x2.7-16 of the dwarf value (same cluster gap as Coma). Virgo's pull on us: 0.003 a0 (negligible).
- Ursa Major members vs field: +0.106 +/- 0.047 dex (2.2 sigma, pre-registered; narrow miss of "within 2 sigma"); post-hoc
  clipped 1.2 sigma, sign opposite to MOND external-field effect; likely field distance errors. No environment effect established.
- Milky Way: law gives 168-183 vs ~200 km/s (8-16% low; crude).

## Iteration 96 -- missing measured input for galaxies + clusters (missing_input/)
- a0_eff = a0 (X/Xref)^n with X = mass, well depth, size, gas fraction, surface density; SPARC slope vs cluster need (x5.3 / x17).
- Pre-registered least squares: mass/depth/size slopes COMPATIBLE with x5.3 (EXPECTATION MISS; predicted ~0). Gas fraction and
  surface density excluded (30-64 sigma). Post-hoc: trend is only the smallest quarter of galaxies; upper 75% flat -> clusters x1.1.
- Open, testable: well-depth law (EMOND-like) vs flat a0, decided by galaxy groups (x2-3 vs x1).

## Iteration 97 -- viewing angle and combined galaxy spin in clusters (spin_angle/)
Spin keeps orientation (gyroscope) but adds no pull: spin/orbital J 2e-3 aligned, 6e-5 random; spin mass 5e-7; frame-dragging
1e-5 vs +400% needed. Viewing angle: x1.3-2 per cluster, averages out. Do not re-propose spin/angle as the cluster input.
Side note: galaxy inclination errors may explain the low-a0 dwarf tail of iteration 96 (untested).

## Iteration 98 -- trace back: made together or pulled together? (trace_back/)
Timing argument: MW+M31 and Virgo infall both started moving apart with the expansion and were reversed by gravity (pulled
together, not made together). Mass needed: MW+M31 x28 visible; Virgo x5.4 (same as Coma speeds). Third independent sight of the gap.
Expectation miss: MW-M31 turnaround 8.5 Gyr (predicted 4-8).

## Question (Coalesce): could the visible-mass or density measurement be off?
- Stars: mass-per-light uncertain ~x2, but stars are ~15% of cluster ordinary matter -> at most +15%.
- Gas: X-ray brightness ~ density^2, so clumping makes gas mass too HIGH, not low; SZ effect (~density, independent) agrees.
- Hidden ordinary matter x5: total ordinary matter is fixed by Big Bang deuterium (D/H ~ omega_b^-1.6 -> 5x baryons = ~13x
  less deuterium than measured) and by the CMB peak pattern; microlensing surveys limit dark compact objects. Clusters already
  hold the cosmic share of ordinary matter. Excluded.
- Gravity-side mass wrong: speeds, lensing, X-ray hydrostatic and trajectories (iteration 98) all agree within ~x1.3; one shared
  error would have to be a change in gravity itself (the MOND route, which fails clusters).

## Idea (Coalesce): heat seeks mass / extra pull is a heat-transfer effect
- All energy gravitates (E = mc^2, and pressure counts): Coma's 8 keV gas adds 1.3e-5 of its mass as heat; need +400%.
- Heat flows OUT of clusters (X-rays radiate away); radiation pressure pushes outward.
- Decisive data: Bullet Cluster -- the heat is in the hot gas, the extra pull sits with the galaxies, offset from it.
  Trend is backwards: cold dwarf galaxies (gas ~1e4 K, heat ~1e-9 of mass) show the LARGEST discrepancy.
- Serious relative: entropic/emergent gravity (Verlinde 2016) = gravity as thermodynamics; already our Family 1 rule 5
  (a0 = cH0/6); fits galaxy lensing roughly, reported to struggle in cluster cores (Ettori+2017, from memory). Excluded as heat.

## Question (Coalesce): have we ruled out trajectory (galaxies just passing through, not held)?
- Unbound clusters would disperse in a crossing time (1 Mpc / 1000 km/s = 0.98 Gyr); after 10 Gyr spread over ~10 Mpc. Clusters are
  compact and common at all ages -> they are held.
- Lensing measures mass with no assumption about motion or balance; X-ray gas (sound-crossing ~1 Gyr) is in balance and gives the
  same mass. Trace-back (iteration 98) already used actual trajectories and still needed x5-28.
- Ruled out as the explanation of the gap; it does add ~x1.3 uncertainty per cluster (merging clusters out of balance).

## Question (Coalesce): what in known physics is elastic?
Solids (atomic springs); rubber (ENTROPIC elasticity: pulls harder when hotter -- the respectable link between heat and pull);
neutron-star crust (stiffest known solid); nuclear matter; QCD flux tubes between quarks (constant-tension strings, ~1.4e5 N);
magnetic field lines (tension B^2/mu0, Alfven waves; in Coma ~1% of gas pressure -> cannot hold clusters); superfluid vortex
lattices (Tkachenko waves); spacetime itself in GR (stiffness c^4/8piG = 4.8e42 N; gravitational waves; Sakharov's 'metric
elasticity'). Our grid's tension (elastic_grid/, 5.3e-10 Pa) is set by dark energy, not by these.

## Idea (Coalesce): the missing pull is an ABSENCE (empty regions push matter toward clusters)
- Real effect: relative to the average, an empty region acts like negative mass; voids push outward. Observed: Local Group
  pushed away from the 'Dipole Repeller' (Hoffman+2017) at ~ hundreds of km/s.
- But a push from absence = the pull of everything else (same gravity, counted differently); it creates no extra total pull.
- Size inside a cluster: a void (-80%) 20 Mpc away stretches a 1 Mpc cluster by ~3e-15 (ordinary matter) to ~2e-14 m/s^2 (all
  matter) vs Coma's own 3e-11 -> ~1e-4 to 6e-4 of it; and it moves the whole cluster rather than holding its galaxies in.
- Lensing: voids DE-magnify (seen, weak); cluster lensing is concentrated positive mass at the cluster. Excluded as the gap.

## Idea (Coalesce): path of least resistance
- Already the rule of motion: principle of least action; in GR bodies follow geodesics (straightest paths in curved spacetime).
  It says HOW things move, not how much pull there is; the curvature still needs a source.
- Flow version = Family 1 'fluid-tube network that thickens with flow' (network/): gave the MOND law and v^4 ~ M for galaxies
  (exponent and a0 put in by hand), so it inherits MOND's cluster failure (x5, iterations 94-96).
- Matter does reach clusters along filaments (easiest channels), which changes the route, not the total pull. No new test.

## Coalesce: 'a pull against our motion would slow us down, not just pull us together' + 'why treat gravity as different?'
- Correct, and measured: we recede from Virgo ~185-250 km/s slower than pure expansion (1112 km/s at 16.5 Mpc) (Virgocentric
  infall). Linear theory (all-matter universe) -> extra mass inside our distance ~7-10e14 Msun, matching Virgo's 6-7e14 from
  speeds/infall; visible ~1e14. A fourth independent weighing (the slowdown itself), same x5-7 gap.
- Gravity is NOT treated differently: the extra-mass reading uses the same Newton/Einstein gravity everywhere (it is just more
  mass). The 'different gravity' reading (MOND) is the one that fails clusters.

## Coalesce: 'if the extra pull is everywhere, why only clusters, and why are we moving away? contradiction?'
- Not only clusters: galaxies (largest in small dwarfs), MW+M31 (x28), CMB, structure growth all show it.
- Moving away while pulled = ball thrown upward: the Big Bang start (1112 km/s away from Virgo at our distance) beats Virgo's
  braking (185-250 km/s); inside ~7 Mpc the motion has already reversed. One force, two outcomes set by starting speed.
- Consistency check passes: the SAME Virgo mass (6-9e14) explains both galaxies held inside and our slowed recession outside.

## Idea (Coalesce): uneven expansion explains the whole thing (no extra mass)
- Respectable for DARK ENERGY: backreaction / 'timescape' (Buchert; Wiltshire) -- uneven expansion averaged can mimic
  acceleration; claimed competitive with Pantheon+ (Lane+2024, from memory). Testable with our pipeline (not run).
- For the missing pull: bound systems (galaxies, clusters) do not expand; the expansion stretch at 1 Mpc in Coma is 1.0e-13 m/s^2
  OUTWARD vs 2.6e-11 INWARD needed: local expansion would need to be ~16x average AND reversed (contracting). In Einstein's
  equations a region contracts only if something gravitates (Raychaudhuri: density + shear), so it brings the mass back.
  Lensing (Bullet Cluster) puts the pull with the galaxies; CMB peaks need the extra matter when expansion was smooth to 1e-5.
- Verdict: plausible for dark energy, excluded for dark matter.

## Iteration 99 -- uneven expansion (timescape) as dark energy (timescape/)
SN alone ~ tie with LCDM (+5.1/-1.4/+2.0); BAO shape +4.6; combined +29/+2.5/+32 vs LCDM (SN want void fraction ~0.8, BAO 0.69).
Our law best on all combinations (-4.9 to -6.4 vs LCDM). Expectation misses: small (BAO better than predicted; Union3 combined tie).

## Iteration 100 -- does the 'when' matter? era-by-era fits (timescape/)
Timescape's void fraction differs between eras (BAO-only, early vs late: 2.8 sigma vs LCDM 0.5; raw max 3.1-5.0 sigma incl. SN, inflated by
range-edge hits); LCDM's Om stays consistent (0.5 sigma BAO; 0.9-2.3 sigma overall, DES control a mild miss). The SN-BAO mismatch is
an era effect, and it argues against timescape's built-in timeline.

## Queued (Coalesce): Aharonov-Bohm effect -- after the missing-pull brainstorm
- AB effect: a charged particle's quantum phase shifts from the electromagnetic POTENTIAL even where the force is zero
  (Aharonov & Bohm 1959; Tonomura 1986 confirmed). Gravitational version measured with atom interferometers
  (Overstreet et al., Science 2022, from memory): phase shift from a mass's potential with negligible force.
- Relevance: (a) quantum-gravity track -- gravity acting on quantum phase is one of the few lab handles on gravity + quantum;
  (b) missing pull -- AB shifts phases, not classical orbits, so by itself it adds no force to galaxies; a link would need a
  mechanism turning a potential/phase effect into motion. Needs a number before it becomes a test (goal-post rule).

## Brainstorm: what the Aharonov-Bohm effect suggests for the missing pull (Coalesce, Oct 5 2026)
AB lesson: the POTENTIAL (how deep you sit), not only the force, can have physical effects; gravitationally, depth = clock rate.
1. Depth-dependent gravity (EMOND-like: a0 grows with potential depth). Depth Phi/c^2: galaxy (150 km/s) 2.5e-7, cluster
   (1400 km/s) 2.2e-5 (~90x deeper). Iteration 96: pre-registered fit compatible with x5.3; post-hoc says flat above dwarfs.
   Direction matches the dwarf tail (shallow -> smaller a0). DECIDER: galaxy groups (depth in between) -- x2-3 vs x1. Top candidate.
2. Grid clocks: deeper wells tick slower (stamp picture); if the grid's response is set by local tick rate, (1) follows. Same test.
3. Enclosed-flux version (AB phase = flux through the loop): for an orbit, the 'flux' would be the galaxy's spin
   (gravitomagnetism) -> ~(v/c)^2 ~ 1e-5. Excluded (iteration 97).
4. Topology/holes (AB needs an excluded region): defects in the grid (cosmic-string-like) give lensing without pull. Does not help.
5. Wave-like dark matter (ultralight, ~1e-22 eV; quantum phase across kpc): real candidate in the literature but it IS dark matter.

## Iteration 101 -- depth law vs groups and deepest galaxies (groups/)
Depth law (n = 0.33, tuned to clusters x5.3) predicts groups x1.38, deepest galaxies x1.89; measured ~0.7-1.2 and 1.16 [0.96-1.77].
Mildly disfavoured (~1-1.5 sigma each), not excluded. Decider: hot-gas groups / poor clusters (sigma 300-600, predicted x2.5-4).
Note: web-tool table transcription failed a spot check (fabricated-looking luminosity column) -> discarded; never use tool-transcribed
tables without a recomputation check.

## Iteration 102 -- tip of the Bullet Cluster's curvature from visible matter (bullet_tip/)
Visible matter puts the tip on the hot gas under Newton (bullet gas) AND under the galaxy rule (main gas); lensing puts it on the
galaxies ~200 kpc away. Offset-free differences miss by 4.6 sigma (Newton) and 5.1 sigma (galaxy rule). Any 'no new stuff' idea must
explain why curvature peaks where the galaxies are, not where most visible mass is.

## Question (Coalesce): are asteroid belts and other unseen ordinary masses accounted for?
- Star masses come from starlight x stellar mass-to-light from star models, which already include dim stars and dead stars
  (white dwarfs, neutron stars). Planets ~0.13% of a star; asteroid belts ~1e-9; dust ~1% of gas; central black holes ~0.1-0.2% of
  bulges; stars between galaxies (intracluster light, 10-30% of starlight) are measured and counted in modern work.
- Bullet: extra mass needed at the main galaxies ~2.7e13 Msun in 100 kpc = x50 their stars, x5 the gas there.
- Any ordinary matter (any size, asteroids included) counts toward the Big-Bang deuterium total: making clusters' missing ~85%
  ordinary would need ~6x the measured ordinary matter. Microlensing also limits dark compact objects of planet-star mass.
  (Asteroid-mass window is open only for non-ordinary objects, e.g. primordial black holes -- which would be 'new stuff'.)

## Idea (Coalesce): primordial black holes from the Big Bang as the missing pull
- Known physics (gravity + black holes), no new particle; formed before the first minutes from radiation, so NOT counted in the
  deuterium ordinary-matter budget. Collisionless -> would ride with the galaxies in the Bullet Cluster (tip at galaxies, iteration
  102) and act as cold dark matter for the CMB and structure.
- Open window for ALL of the missing mass: asteroid mass ~1e17-1e22 g (literature, from memory). Lighter: evaporate (Hawking
  radiation, gamma-ray limits); heavier: microlensing (HSC, OGLE, EROS), LIGO merger rates, CMB accretion.
- Caveats: never detected; forming enough needs early-universe ripples ~2500x larger in amplitude (~1e6-1e7x in power) on tiny scales than measured on large scales
  (an assumption about the very early universe). Still has the galaxy-regularity issue of cold dark matter (Tully-Fisher, one a0).
- Near the Sun (local missing-mass density 0.4 GeV/cm^3): one every ~3.5 AU (1e17 g) to ~160 AU (1e22 g) -- some inside the Solar System; each smaller than an atom (1e17 g: ~1.5e-13 m).
- Grid link to check: the grid's density cap (no singularity) changes how small black holes end (remnants instead of full evaporation)
  -> could shift the lower edge of the window. Candidate test.

## Question (Coalesce): could sheer density/pressure in the Big Bang make many small black holes? (estimate, not pre-registered)
- No, not by density alone: everything was equally dense and flying apart (no direction to fall); radiation pressure resists.
  Collapse needs a patch ~45% denser than its surroundings (threshold ~0.45).
- To make all the missing mass (1e17-1e22 g, forming at 1e-22 to 1e-17 s), a fraction ~1e-17 to 4e-15 must collapse -> ripples
  ~0.05 needed; measured ripples ~2e-5 (CMB scales) -> ~2500x too small. With measured ripples the collapse fraction is ~10^(-1e8).
- Grid graininess (one bit per 1.67 l_P grain) at that horizon: N ~ 2e73 grains -> 1/sqrt(N) ~ 2e-37. Cannot seed them.
- Coalesce: primordial black holes not required; recorded as possible but needing an unseen small-scale feature.

## Idea (Coalesce): black holes could have smoothed the early universe (smoothness is a result, not a starting point)
- Fingerprints it would leave: accretion heating -> extra ionization (Planck limits on accreting black holes); evaporating ones ->
  energy injected at 1 s - 1e12 s, changing light-element amounts and the CMB's perfect heat spectrum (FIRAS: deviations < ~5e-5).
- Only lumps above ~45% collapse; 5-40% lumps would remain and be seen on CMB/BAO scales. Black holes act locally.
- Causality: CMB patches > ~2 deg apart never exchanged signals by 380,000 yr (horizon problem), yet match to 1e-5. A local smoother
  (black holes, diffusion) cannot match regions it never reached. The large-scale smoothness must be built in or set before.
- A REAL smoother exists on small scales: photon diffusion (Silk damping) erases lumps < ~few Mpc before 380,000 yr; its heat
  is checked via the CMB spectrum. On asteroid-black-hole scales the record is essentially blank -> cannot exclude local smoothing there.

## Iteration 103 -- off-centre in a dispersal? supernova direction test (off_centre/)
Near shell (z < 0.05): 4.0% +/- 0.7% toward the Great Attractor/Shapley region (zCMB), 1.7% after flow correction -- a local pull.
Middle/far shells: zero (far < ~1.5% at 95%), direction not consistent, not toward CMB or quasar dipoles. Off-centre (same-direction
lopsidedness at all distances) not seen. Thinking note: in pure speed-sorted dispersal, every piece sees the same Hubble law, so
position shows only through density/deceleration differences by direction.
Expectation misses: near-shell dipole stronger than predicted (zCMB); middle shell too sparse for the predicted precision.

## Iteration 104 -- do large-scale anomalies share a direction (far-off centre)? (anomaly_axis/)
11 directions: alignment p = 2.6% (signs as published) / 8.2% (sign-free); common direction (l,b) ~ (260, +12); 6-8 of 11 within 45 deg;
cold spot and parameter dipole far off. Mild, not blind, list-selection inflated -> not evidence for a centre. Expectation miss:
sign-free alignment weaker than predicted. Revisit with Euclid / SKA / Rubin all-sky counts.

## Hypothetical (Coalesce): assume a far-off centre toward (l,b) ~ (260, +12). What follows?
- Model needed: dispersal with centre at distance D in that direction; fit D to (i) quasar/radio count excess, (ii) supernova far-shell
  limit (< ~1.5%, iteration 103), (iii) CMB dipole aberration (Planck: our speed from aberration agrees with the dipole -> intrinsic part
  small, from memory).
- Signatures that would confirm it: lopsidedness GROWING with distance along that axis (local flows fade instead); dark-energy strength
  differing between the hemisphere toward the axis and the one away (testable now with supernovae); motions of distant clusters (kSZ)
  lining up with the axis; galaxy counts in Euclid/Rubin/SKA.
- Consequences: dark-energy law becomes a local average with a direction dependence; missing pull unchanged (local); grid gets a
  preferred LOCATION on top of its preferred time (stamp), and the stamp would vary with distance from the centre.
- Immediate test proposed: hemisphere split of supernovae (toward vs away from the axis), dark-energy law fitted in each.

## Iteration 105 -- hemispheres toward/away from (260, +12) (hemispheres/)
A (no dark energy, no dark matter): fails in both halves, nothing direction-specific (p 62-75%).
B (dark energy): dark-energy share 0.705 toward vs 0.640 away (law: 0.730 vs 0.655); random-axis p = 3.5-3.7% at z > 0.05 (main),
12-13% at z > 0.01. Expectation MISSED (predicted p > 0.05): a ~2 sigma hint of direction-dependent speed-up toward the anomaly axis.
Caveat: survey mix differs by hemisphere. Next: survey composition, Union3/DES by direction, DESI BAO by direction.

## Iteration 106 -- robustness of the hemisphere split (hemispheres/)
Pantheon+ drop-one-survey: split persists (p 8.7-12.3%), not one survey's doing (expectation missed), but baseline significance moves
3.7% -> 8.3% with analysis details. Union3 (independent calibration, simplified): opposite sense, p = 64%. Verdict: not reproduced;
likely a fluctuation. Far-off centre: no supernova support; not excluded. Lesson: a 2-sigma direction hint needs an independent
catalogue before it means anything.

## Calculation (Coalesce): run the expansion equation in reverse -- how do the 'doors' open? (reverse_bang/)
Today's visible universe (93 billion ly across) shrinks to: 85 million ly at 380,000 yr; 250 ly at 3 min; 18 ly at 1 s; 4 AU at 1e-11 s;
~140 m at 1e-30 s; 0.017 mm when density hits the grid cap (0.41 Planck density, 4.7e31 K, 1.5e-44 s after the classical t = 0).
Classical equation: infinite density 1.5e-44 s earlier. Grid cap: expansion rate falls to zero -> a bounce (mirror-image contraction before).
Not a point: everything shrinks together everywhere; the patch at the cap holds ~7.5e90 regions that had never been in contact
(light-travel region ~0.5 Planck length) -> they all 'open' at once. The grid's global time stamp would supply the simultaneous
start for free (a preferred 'now'); its graininess gives ripples ~1e-37, far below the measured 1e-5 -> the grid explains the
synchronised, smooth opening but not the seeds of structure (open problem; inflation's main job).

## Re-asked (Coalesce, Oct 5 2026): what would the grid's bounce do? -> already done (Family 6, bounce/). Supplement added:
mirror radiation-era contraction gives n_s = 3 for k > k_eq (power x370 vs x0.90 measured) -- second failure of bounce-without-
inflation; bounce features otherwise ~1e30 below observable scales. Bounce + inflation: low-l suppression dchi2 -1.4 (not evidence).
Status unchanged: bounce replaces the infinite-density point but makes no visible imprint without an (added) inflaton.

## Iteration 107 -- Einstein's static universe at the Planck scale as the start (einstein_static/)
Planck-radius Einstein universe: 0.06 Planck density (cap 0.41); holds ~8 units of entropy vs 1e89 -> needs inflation-like
conversion (68 e-folds) to become ours (emergent-universe prior art). Our DE law is infinite in a static phase (cut-off needed).
NEW LEAD: area-law heat capacity (our grid's entropy) + thermal jiggling in a quasi-static hot phase -> scale-invariant seeds;
amplitude fixes T = 4.6e-5 T_P. A Lambda-balanced static universe cannot be both that hot and big enough (x5e25). Needs a quasi-
static phase held by the grid's stiffness. Prediction to derive: blue-tilted gravitational-wave seeds (n_t > 0).

## Iteration 108 -- grid-held hot still phase (einstein_static/)
No adjustable numbers: seeds 2e8-2e9 too strong (fails). One adjusted number (T = 4.6e-5 T_P): fits size/tilt; predicts blue GW tilt
n_t = +0.035 (untestable soon: 2.6e7 below LIGO). Holding it needs 2.4e97 Pa: grid's Planck stiffness suffices but must relax x9e122
to today's 5.3e-10 Pa = the dark-energy SIZE problem again. Links 'seeds' and 'size' into one problem; solves neither.

## Question (Coalesce): why is the universe cooling, where does the heat go? (cooling/)
- Cooling = stretching: each photon's wavelength grows with the expansion (energy ~ 1/a); particles slow. Entropy of the CMB is
  conserved (no heat flows anywhere; adiabatic). Since z = 1090 each CMB photon lost 99.9% of its energy.
- In Einstein gravity there is no global energy conservation for expanding space (no time-translation symmetry); local balance holds.
  Same rule lets dark energy's total GROW with volume.
- Test 'the heat goes into dark energy': today dark energy gains 2.3e4 x more than radiation loses; losses are early (~1/a), dark
  energy grows late (~a^3); CMB limits early dark energy -> fails on rate and timing. Cumulative match (z ~ 7600) is start-dependent.
- Grid angle: our grid HAS a global time (stamp/Khronon), which in principle allows a conserved total energy including grid tension;
  not derived. Candidate question for the quantum-gravity track.

## Idea (Coalesce): dark matter = regions of space that cool and contract themselves
- For it: the extra pull sits with cold things (Bullet galaxies, not the hot gas; cold dwarfs need the most).
- Against: (1) dark matter already 5.4x ordinary matter at z = 1090 when temperature was uniform to 1e-5 (no cooled regions yet);
  (2) if built from cooling, radiation lost since z = 1090 = 38% of dark matter's energy (since z = 3400: 119%) -> dark matter would
  have grown strongly since the glow; early (CMB) and late (BAO/lensing) dark-matter amounts agree to a few % (from memory);
  (3) at fixed pull strength the extra pull does not depend on gas content (iteration 96 gas-fraction slope -0.01 +/- 0.12) and
  ellipticals with hot gas follow the same relation as cold spirals (Lelli+2017, from memory); (4) contraction of space needs a
  source in Einstein gravity (Raychaudhuri), i.e. the mass returns.
- Verdict: pattern 'cold <-> pull' is real but follows from the fact that hot gas is pressure-supported and does not clump; not a cause.

## Work backwards from clusters (Coalesce): what would the 'cooling' have to supply? (cooling/infer_from_clusters.*)
Coma's extra pull = 1.3e15 Msun = 2.3e62 J. Heat in its gas now: short x2e5; X-ray cooling over 13.8 Gyr: short x7e6; expansion cooling
of the region that fell in: right size (0.4-1.3x) but circular (equality is defined by the dark-matter amount) and wrong timing (cooling/cooling_dm: dark matter already present at z = 1090).
Shape: extra pull ~ sqrt(g_bar x scale) in both galaxies and clusters, scale x17 larger in clusters, which are ~44x HOTTER -> hotter
needs more: opposite to 'cooling causes it' (same as the depth law, iterations 96/101).

## Coalesce: 'the dent is made by the mass, not the heat; cooling does not remove the dent'
- Agreed: heat adds ~1e-5 of a cluster's dent; a cooled object keeps its dent while its glow fades.
- Reading 1 'dents from cooled ordinary matter that went dark' (dead stars, cold gas, planets): still ordinary matter -> deuterium cap
  (x6 short) and microlensing limits (earlier entries). Excluded.
- Reading 2 'the grid keeps a dent where mass USED to be' (dent memory): Bullet Cluster lensing peaks sit at the galaxies' CURRENT
  positions ~200 kpc past the collision point, not along the path or at the stuck gas -> dents move with something now there. Excluded.
- What survives is literally 'cold, dark mass that makes dents' = cold dark matter; open question is only what it is (not ordinary).

## Coalesce: 'find when the thermal transfer happened -> what cold dark matter is' (dm_thermal/)
Two classes: (A) once in heat contact (thermal relic): mass > ~10 MeV (BBN/N_eff, mem) -> contact ended before ~3 s; freeze-out times:
1 GeV ~1e-4 s... 100 GeV ~1e-8 s, 10 TeV ~1e-12 s; abundance fixes <sigma v> ~ 3e-26 cm^3/s; must be cold by ~days (Lyman-alpha).
(B) never in contact (axion-like, primordial black holes, or dust tied to the grid's clock -- 'dark matter as integration constant',
Mukohyama 2009; mimetic gravity): no 'when'. Grid-native candidate = (B)-type clock dust: born with the cosmic clock, cold, collisionless
(rides with Bullet galaxies). Not yet derived; its amount (5.4x ordinary matter) would be a second 'stamped' number like dark energy's size.

## Coalesce: infer dark matter's composition from the time and the ingredients available (dm_thermal/inventory.*)
Known ingredients of the first seconds checked against: stable, dark, cold, collisionless, not counted by deuterium, 5.4x ordinary.
Excluded: light/gravitational waves (hot), quarks/gluons -> baryons by 1.4e-5 s (deuterium), charged leptons, W/Z/Higgs/top (decay),
neutrinos (hot, <= 0.6% of need with sum m < 0.064 eV), nuclei/atoms (deuterium x6), hadrons (decay).
Survivors made of KNOWN physics: (1) quark nuggets formed at the quark-hadron transition (~1e-5 s; Witten 1984) -- hidden from
deuterium; needs stable strange-quark matter, survival debated (mem); (2) primordial black holes (asteroid window, needs big ripples);
(3) spacetime 'clock dust' from the grid's preferred time (amount not derived). Everything else would be a new particle.

## Coalesce: dark-matter pieces need not be stable -- they could run on a loop (break and re-form)
- Fair: only the TOTAL dark mass must persist (as with neutrons in neutron stars, kept by a decay/capture loop -- Urca process).
- Constraint if the loop passes through ordinary matter: ordinary matter at 3 min (deuterium 0.0222 +/- 0.0005) and at 380,000 yr
  (CMB 0.02239 +/- 0.00015) agree -> at most ~5.5% of ordinary matter = ~1.0% of dark matter leaked in between (2 sigma).
  Visible decay products (photons, electrons) are limited further (lifetimes >> age of universe; mem).
- Re-forming heavy objects from scattered pieces needs early-universe density/temperature -> today a loop through ordinary matter
  becomes a one-way leak. A loop that stays INSIDE dense objects (quark nuggets: surface evaporation re-absorbed) or entirely within
  a dark sector is allowed. Quark-nugget survival with re-absorption: debated in the literature (mem).

## Coalesce: can a combination of particles be transparent?
Yes: (1) equal +/- charges bound together (atoms) are transparent except at their own colours (lines) -- the universe itself turned
transparent at 380,000 yr when electrons and protons combined; (2) neutrons: charged quarks summing to zero, nearly invisible to light;
(3) quantum interference can make an opaque medium transparent at one colour (electromagnetically induced transparency); (4) DENSE
LUMPS are transparent by sparseness: nuclear-density lumps of 1e14-1e20 kg would block only ~1e-17 to ~1e-19 of light across the whole
universe and ~1e-16 to ~1e-18 across our galaxy's halo (transparency.*). So quark nuggets would be dark simply because they are so compact -- consistent with them as dark matter.
Being transparent is necessary, not sufficient: they must also not glow or collide much.

## Quark nuggets as all dark matter: mass window (dm_thermal/nuggets.*)
Earth hit rates computed: 1 kg -> 7e5/yr; 1e9 kg -> 1 per 1.4e3 yr; 1e15 kg -> 1 per 1.4e9 yr (invisible to Earth searches).
Literature (mem): Earth/mica/detector searches exclude light lumps up to ~1e4 kg; microlensing (HSC/EROS/OGLE) excludes ~2e19 kg -
10 Msun for any compact object. Open band ~1e4 - 2e19 kg. Early-universe survival needs mass >~1e15-1e25 kg (very uncertain;
re-absorption 'loop' helps). Verdict: alive in the asteroid band if survival works there; not excluded, not favoured. Same open band
as primordial black holes -- future microlensing/femtolensing and gravitational-wave-detector transits could probe it.
CORRECTION (verified, MNRAS 537, 1056, 2025): viable quark-nugget window is 1e10 - 1e18 g = 1e7 - 1e15 kg (0.2 mm - 8 cm), after mica,
seismic, compact-star runaway, femtolensing and microlensing limits; survival scenario gives baryon number ~1e35 (~2e8 kg) -- inside it.
Conditional on unproven quark-matter physics. My from-memory band (1e4 - 2e19 kg) was too wide.

## Quark nuggets, next step (dm_thermal/nuggets_profile.*)
In the verified window (1e7-1e15 kg): collision area/mass 2e-16-1e-13 cm^2/g (Bullet limit ~1) -> behave exactly like cold dark matter
on cosmic/galaxy scales (1e27-1e35 per galaxy); so same successes AND same galaxy-regularity puzzle. Unique signal is local: Earth
crossings at 250 km/s depositing ~100 kt (1e7 kg) to ~2e7 kt (1e15 kg) along a 12,700 km track, once per ~14 yr (1e7 kg) to ~1e9 yr (1e15 kg).
Formation: Witten's mechanism needs a first-order quark-hadron transition; lattice QCD says crossover at zero density. Escape routes
(MNRAS 2025 reappraisal): large lepton asymmetry pushing the early universe through the first-order region, percolation clustering,
hadronic instability. The 5.4 ratio would need ~84% of all baryon number trapped (total asymmetry x6.4 the deuterium value): not derived.

## Hypothetical (Coalesce): assume quark nuggets ARE the dark matter -- what then?
- Physics: no new particle; Standard Model + gravity suffice. Strange quark matter is the true ground state of matter -> some 'neutron
  stars' are strange stars (smaller radii; NICER mass-radius data), strangelets in cosmic rays (AMS-02), neutron-star conversion events.
  Total quark asymmetry x6.4 the deuterium value; if formed via a lepton asymmetry, Big-Bang helium shifts (hint: EMPRESS helium
  anomaly, from memory). WIMP/axion searches keep finding nothing (prediction).
- Signals: straight-line 'quakes' through Earth (once per ~14 yr at 1e7 kg); cosmic-ray strangelets; strange-star radii.
- Our project: the grid need NOT supply dark matter -> its 'clock dust' must be absent or tiny (a constraint on the grid); clusters'
  missing pull solved by mass; galaxy-regularity puzzle remains (as for any cold dark matter); dark energy and quantum-gravity tracks
  unchanged. Nuggets live at nuclear density, far from the Planck scale: no quantum gravity needed for them.

## Helium hint and nugget formation (dm_thermal/helium_lepton.*) -- literature check, not pre-registered
EMPRESS XV (2025): Y_P = 0.2402 +/- 0.0040, xi_e = 0.05 +0.02 -0.03 (N_eff 2.54, ~2 sigma). Converts to lepton asymmetry ~0.0018 per
entropy. Allowed total |l| < 1.2e-2; 2025 analysis (arXiv:2511.11995): even maximal flavour asymmetries reach mu_B ~250 MeV < 450 MeV
where lattice QCD would allow a first-order transition -> the lepton-asymmetry route to forming nuggets is CLOSED in standard cosmology.
Helium hint is ~7x below even that maximum. Remaining nugget-formation routes: percolation clustering, hadronic instability (unproven).
Quark nuggets: still allowed observationally, but their formation now lacks a working mechanism. Downgraded.
(Could not read PRL 128, 131301 abstract: 403 / rate-limited.)

## Coalesce: the start was violently vibrating, not smooth (rough_start/)
- Agreed it need not be smooth at the tiniest scales: large-scale smoothness (1e-5) is measured; Planck-scale roughness is not.
- Shaking that ended as gravitational waves is capped at ~8% of the light's energy (N_eff); the rest must have turned into heat --
  i.e. the hot Big Bang can BE the shaking, thermalised. Hot-fluid pressure/diffusion then erases small-scale lumps (except collapses).
- Collapses at the Planck scale + the grid's density cap (no complete evaporation) -> Planck-mass leftovers (22 micrograms) as dark
  matter (prior art: MacGibbon 1987; Barrow-Copeland-Liddle). Need only 1 in 5.5e27 Planck regions to collapse -> ripples ~0.04 at the
  Planck scale (~2000x rougher than galaxy-scale ripples). A FULLY chaotic start (ripples 0.3-1) overproduces by >~1e26 -> excluded
  unless leftovers evaporate. One adjusted number (ripple size) for one datum (amount): a fit, not a prediction. Gravity-only: ~3
  pass through Earth per second; undetectable now. New candidate tied to the grid's cap; record as lead.

## Coalesce: stars with a neutron star hidden inside (Thorne-Zytkow objects) in clusters
- Real proposal (Thorne & Zytkow 1977): a red supergiant swallowing a neutron star; candidate HV 2112 (debated). Short-lived (~1e5 yr?),
  rare (a handful per galaxy at any time, mem). They shine as supergiants, so their light is counted; the hidden neutron star (~1.4 Msun)
  is ordinary matter inside the deuterium cap. Cannot supply the x5 cluster pull.
- Related and useful: 'Hawking stars' (Bellinger et al. 2023, mem) -- stars with a captured tiny primordial black hole at the centre;
  star-quake (asteroseismology) signatures could test the asteroid-mass black-hole window from the dark-matter discussion.

## Coalesce: objects may be heavier than their light suggests (hidden dense cores) (hidden_mass/)
To close the gap the STARS would need x27 (Coma) to x50 (Bullet main galaxies) their light-based mass (gas mass comes from X-rays,
not light). Checks (mem): galaxy-centre motions and strong lensing give true star mass 1-2x light-based; Thorne-Zytkow-type hidden
neutron stars add ~10%; and x27-x50 heavier stars would breach the deuterium cap (~5-6x). Excluded as the cluster solution.

## Coalesce: can a big enough star hide a black hole inside? (answer, mem)
Yes, three known forms: (1) 'Hawking stars' -- a tiny primordial black hole captured at a star's centre; the star looks normal for a
long time (Bellinger et al. 2023); (2) 'quasi-stars' -- huge, puffy early-universe stars powered by a black hole growing inside
(Begelman et al. 2006); JWST 'little red dots' have been proposed as 'black-hole stars' of this kind (2025, debated); (3) failed
supernovae -- a massive star's core collapses straight to a black hole and the star simply vanishes (candidate N6946-BH1).
Mass budget: hidden black holes made from stars are ordinary matter (deuterium cap); only primordial ones are not. Not the cluster
solution, but (1) is a test of asteroid-mass primordial black holes and (2) bears on how giant black holes grew so early.

## Coalesce: clusters' gravity could be shallow and spread evenly across the stars, giving a more 'harmonious' collective pull
- Newtonian gravity adds linearly: N small dents make exactly the sum, no bonus; spreading mass out changes the SHAPE, not the total
  pull at a given radius (only the mass inside counts -- shell theorem). Einstein's non-linear correction ~ depth (sigma/c)^2: 2.5e-7
  (galaxy) to 1.1e-5 (cluster) -> 'harmony' bonus ~1e-5 of the pull vs +400% needed.
- Data on shape: lensing shows cluster mass CONCENTRATED (peaked at central galaxies, Bullet tip on galaxies), not shallow/even.
- Galaxy-rule (MOND) non-linearity is the real 'collective' option; already computed for the Bullet (iteration 102: still misses) and
  per-galaxy addition (galaxies_lensing/cluster_review: overshoots, combines non-linearly). Excluded.

## Coalesce: gravity as LEVELLING an uneven universe -- mass fills/reduces dimples rather than making them
- Literal reading (more mass -> shallower dimple -> weaker pull): contradicted everywhere more mass means more pull -- galaxy
  Tully-Fisher v^4 ~ M (slope +3.6, iteration 101 data), cluster lensing mass rises with gas mass/temperature, Solar System.
- Hybrid reading (space starts dimpled; matter collects in the dimples; the unfilled part of each dimple is the missing pull):
  matches how structure grows from early ripples. But (i) a static dimple with nothing in it is, seen from outside, a mass (Einstein:
  a well needs a source); (ii) Bullet: the dimples moved with the galaxies at ~4500 km/s, so they are MOBILE lumps of curvature that
  carry energy -> they behave as cold dust. This is the grid 'clock dust' / mimetic idea in another picture: curvature not tied to
  ordinary matter. Same open question: what sets its amount (5.4x).

## Iteration 109 -- unexpectedly early clusters (Coalesce) (early_clusters/)
JADES-ID1 (z ~ 5.7, ~2e13 Msun, hot gas; Chandra/Webb Jan 2026): cold dark matter expects 3.3e-5 such halos in the JADES volume
(~4 sigma); 1e-3 (~3 sigma) if mass x2 lower; 2.5e-2 (~2 sigma) if x4 lower. Expectation missed (rarer than predicted). Without dark
matter: none. Early clusters need MORE early pull; protocluster 'total mass' may be region mass (caveat). SPT2349-56 (z = 4.3): gas
>= 5x hotter than predicted -- early black-hole heating.

## Method rule (Coalesce, Oct 6 2026): no picking and choosing anomalies
Every anomaly gets the same three-way judgement -- (a) the theory is wrong, (b) the measurement is wrong, (c) a fluke -- decided
by the same criteria, written down in advance: (1) significance with look-elsewhere counted (~109 iterations here -> ~5 chance
2-sigma 'hits' expected); (2) survives an INDEPENDENT method/dataset? (3) repeats in the same direction as data improve?
Survives (2)+(3) -> evidence against the theory; fades with better data -> measurement; neither -> fluke until retested.
Examples: our supernova hemisphere split (fluke: independent Union3 did not repeat it); early JWST 'too massive' galaxies of 2022-23
(largely measurement: some masses revised down, some light from black holes -- mem); Hubble tension (survives many independent
checks -> points at theory); cluster missing pull (survives 4+ independent methods -> real).
Coalesce addendum: an 'anomaly' that recurs is not a fluke; and absence may only mean we have not looked. Agreed. Rule refined:
judge POPULATIONS, not single objects -- define the surveyed volume, count everything found, compare with the expected count
(handles both 'not looking' and the opposite bias: surveys that hunt for extremes over-select them, and early mass estimates
tend to scatter UP -- Eddington bias). Early massive objects are already a population (several early protoclusters, many
'too early/too massive' galaxies, 'little red dots'), so the JADES-ID1 tension should be tested as a population. Candidate test.

## Iteration 110 -- population count of early ultra-massive galaxies (early_clusters/)
FRESCO (124 arcmin^2, z 4.9-6.6, 3 galaxies log M* 11.04-11.37): fits standard cosmology if ~50% of gas became stars (expected 2.2,
p = 37%); with typical 20% efficiency a 2.3-3.3 sigma excess. -> galaxy-formation efficiency issue, not gravity/dark matter amount.
JADES-ID1 differs: total mass, efficiency-independent; ~4 sigma if 2e13 holds -> needs an independent mass.

## Coalesce: events like GRB 080319B (naked-eye burst) as clues (grb/)
Facts (verified): 19 Mar 2008, z = 0.937 (~7.5 billion ly), peak mag 5.8, naked-eye ~30 s; optical and gamma peaks together (~2 s);
jet pointed straight at us (narrow core + wider cone) -> if typical, most bursts are seen only off-axis and GRBs are more common than
counted. Its own graininess (quantum-gravity) bound: > ~4e-6 to 2e-5 Planck energies -- ~1e5 weaker than GRB 090510 (linear, >1.2 E_P)
and GRB 221009A (quadratic, >1.2e12 GeV) already used here; the grid predicts NO energy-dependent delays (PREREG_53 B3).
Clues more such events can give: (1) graininess tests (need high-energy photons: Fermi/LHAASO-class bursts); (2) a distance ladder to
z ~ 9 to test our dark-energy law beyond supernovae (GRB energy-peak correlations; large scatter, calibration caveats); (3) early star
formation and chemistry via afterglow spectra; (4) burst rates -> how many are beamed away from us.

- GRB POWER CHECK (grb/power.py, power.txt). Could gamma-ray-burst distances (z ~ 1-9) separate our law (beta = 1/2) from constant
  dark energy? Both fitted to current data, then compared in shape (anchored at z = 1): they differ by only +0.001 to +0.004 mag at
  z = 2-9. Burst distances carry ~0.5-1.0 mag scatter each, so the shape error is ~0.10 mag (118 bursts), 0.076 (220), 0.036 (1000).
  Verdict: bursts are ~10-25x too imprecise even with 1000 bursts; a catalogue fit cannot test the law (this would only add free
  calibration choices). No data hunt. The law's test stays with BAO + supernovae + CMB (DESI final, Rubin/LSST, Roman).
  Note: a direct catalogue download failed here (arXiv/VizieR/GitHub blocked from the shell); the power check makes it unnecessary.

- ITERATION 111 (grb/, PREREG_111, RESULT_111): A118 bursts (Khadka+2021) read from the paper's HTML via browser; verified by exact
  column sums and by recovering the paper's Amati fit (gamma 1.10, s_int 0.40). Our law vs LCDM: delta(-2lnL) -0.21 / +0.003 ->
  indistinguishable, as the power check predicted. SLIP logged: my pre-registered slope check used the paper's form while my
  method used the reverse form. FINDING: the direction of the Amati relation is a hidden free choice that flips results
  (best Om 0.07 vs 0.89; EdS and atoms-only universes swap between rejected and fine). GRBs say nothing reliable about
  no-dark-energy universes. Rule added: any GRB distance claim must be shown in both forms.

- ITERATION 112 (quantum_inventory/): Coalesce: "break a cluster down to a quantum system and see if it adds up". Coma: 3.1e71
  protons, 4.5e70 neutrons, 3.1e71 electrons + heat, light, CMB, magnetism, cosmic rays, neutrinos (Pauli-limited trapping),
  black holes, vacuum energy -> 0.180 of the needed mass (short x5.6, robust to radius). Non-particle items total -0.75%
  (vacuum energy subtracts). Naive quantum vacuum 3e120 x too much and repulsive. MISS logged: forgot vacuum term in the
  "<1e-3" expectation. The books do not balance at the quantum level either (not a new measurement of the gap -- it rules out hiding places on the visible side).

- ITERATION 113 (emergent_gravity/): Verlinde emergent gravity, Coma, no free parameter, verified gas profile
  (Briel+1992 via Bonafede+2010). EG/measured: 0.92-0.97 at 2.5 Mpc (HIT), 0.5-0.8 inside 1.5 Mpc; inner 100 kpc set by
  the star-profile choice (0.6 or 3.1) -> not decisive (MISS on 'short >x2'). Post-hoc: EG beats MOND by ~1.5x (spread-out
  gas term). Entropies (k_B): thermal 5.5e78 (CMB + neutrinos dominate, gas 2.4e73), black hole 4.2e97, de Sitter volume
  part 4.2e112, area ceiling 7.2e115, von Neumann of the whole 0 and constant. Matter displaces 1.3% of de Sitter entropy.
  MISS: BH/thermal 1.5e19 not >1e20 (forgot CMB in volume). CORRECTION to 112: gas 1.5e14 -> gap x8.3.
  Open: Bullet Cluster cannot be done with the spherical formula; EG needs a non-spherical version to face it.

- ITERATION 114 (bullet_emergent/): first non-spherical emergent-gravity test of the Bullet Cluster (published tests called
  it 'not a valid test case'). Built from Hossenfelder's covariant EG static limit (div(|grad phi|grad phi) = 4piG a_V rho,
  a_V = cH0/6): curl-free 5.2 sigma, full non-linear solve 5.2 sigma (curl term ~3%); our local Verlinde variant 5.9 sigma.
  Tip on the gas every time. Same failure as the galaxy rule (5.1): extra pull sourced by visible matter follows the gas.
  Only escape left in this family: a field that lags the matter after the collision (not tested). Also flagged: our Coma
  EG ratio 0.70-0.76 at 1 Mpc vs Tamosiunas+2019 '~2x too high' -- different measured masses, unresolved.

- ITERATION 115 (bullet_emergent/, Coalesce: 'describe how a lag should look and find it'): extra pull sourced by matter
  where it was tau ago, tau 0-400 Myr, 3 gas-speed cases -> best 4.8 sigma, never better. A delay points the pull to past
  positions (behind the galaxies), never onto them. Lesson: to follow the galaxies the pull's source must carry momentum ->
  it behaves like matter. Milky Way lag tests (bar, LMC wake) not pursued since no tau fits the Bullet.

- LIGHT AS THE MISSING PULL (Coalesce: annihilation turns matter into light, and light gravitates). Coma's missing 1.5e15 Msun
  as light: light crosses 2.5 Mpc in 8.2 Myr, so it must be refilled at 1.0e48 W (2.7e21 Suns; 3e8 x Coma's starlight;
  1e7 x the brightest quasar), annihilating 2.5e18 Msun over 13.8 Gyr (1e4 x Coma's visible mass). Excluded: we would see
  it, and annihilation happens where gas meets gas (Bullet: wrong place). Lesson: pull that stays needs energy moving slower
  than escape speed (~3000 km/s) -> massive, slow -> matter again.

- QUANTUM PORTRAIT of the missing pull (quantum_portrait/portrait.py; some inputs from memory, flagged). Fermions: Pauli
  packing in Fornax -> mass >= ~250 eV (Coma only >= 3 eV; dwarfs decide). Bosons: quantum wave must fit a dwarf core ->
  mass >= ~3e-22 eV ('fuzzy' end: one wave ~ a galaxy core). Stickiness (Bullet < ~1 cm^2/g): atoms 6e8, neutron-proton
  ~3 cm^2/g -> too sticky; neutrino-like fine. Black-hole form >= 5e11 kg (Hawking). Window > 70 orders of magnitude;
  ordinary atoms, nuclei and known neutrinos (too light/hot) all excluded.

- ITERATION 116 (fuzzy_dm/): wave ('fuzzy') dark matter vs all 34 Simon-2019 dwarfs with measured sigma (checksummed).
  Quantum compactness bound m >= 1.14 hbar/(sigma r1/2): strongest Segue 1 / Grus I ~2e-20 eV (1e-20 conservative); 16 dwarfs
  need > 2e-21; sigma x r varies x315 (not one soliton mass); Fornax-core mass 1.8e-22 excluded x65-100. All 4 expectations
  HIT. Wave DM survives only above ~1e-20 eV, where its waves (<~30 pc) no longer shape dwarf cores.

- ITERATION 117 (around_not_in/, Coalesce: 'the effect would be around it, not in it'): Poisson's law is local, so outside
  material (shells, rings, repulsive or attractive) adds no inferred local mass. At the Sun: measured 68 +/- 4 Msun/pc^2
  within 1.1 kpc (Bovy & Rix 2013) vs visible 43.8 (McKee+2015) or 51.7 -> unseen 16-24, 2.8-4.7 sigma above the 'around'
  prediction of zero. The extra is IN the galaxy at our position (Newtonian reading; phantom if gravity is modified).

- EXPEDITION (expedition/, Coalesce: 'work backwards: how strong would gravity have to be'). Leg 1: SPARC 2803 points ->
  boost follows weakness of pull (0.15 dex) far better than distance (0.27 dex): x1 above 1e-9, x1.5 at 1e-10, x7.8 at
  ~2e-12 m/s^2. Coma x1.4 above trend; Bullet location and early universe not covered. Leg 2: split H_total (MOND with
  external field) vs H_self (source's own pull): H_self predicts x~7 for 1 mg lab masses and x~2600 faster gravitational
  entanglement in proposed quantum experiments -- a lab/quantum discriminator. Wide binaries (Gaia DR4) test H_total.

- ITERATION 118 (cluster_pairs/, Coalesce: 'compare same-size clusters where gravity differs'): 31 clusters+groups
  (Vikhlinin+2006, Sun+2009, checksummed). Boost x6.5-11.5. Visible-pull rule needs a = 2.7-3.5e-10 (x2-3 galaxies; I
  expected x5-20 -> MISS). Same-size scatter 0.04 dex: 4.9 sigma combined but 2.3 sigma within one sample and explainable
  by ~30% star-mass variation -> inconclusive. Visible fraction vs size slope 0.12-0.44 vs rule's 0.7-1 -> 2.6-8 sigma
  (depends on star fractions). One visible-pull rule cannot cover galaxies, groups and clusters.

- ITERATION 119 (cluster_points/, Coalesce: 'measure each point independently, no convenient boundary'): 83 boundary-free
  points from 64 systems. Measured/galaxy-rule: inner x2.4-3.0, outer x1.4-1.6; offset rises with visible pull (x1.4 ->
  x2.7), opposite to the galaxy rule. All 3 expectations HIT. Conventions removed, conclusion unchanged and sharper:
  clusters' extra pull is concentrated toward their centres, where a weak-pull rule gives least help.

- CONVENTIONS AUDIT (conventions/CONVENTIONS_AUDIT.md, Coalesce: 'check the theories for conventions, even borrowed
  equations'). Sorted A (bookkeeping, 6), B (modelling choices that can change results, 12), C (hypotheses dressed as
  conventions, 12). Drill 1 (mass-to-light 0.2-0.8): galaxy pattern survives (scatter 0.146-0.159 dex), weak-pull boost
  x9-11 robust; switch-on point moves; M/L > ~0.6 gives impossible boost < 1 in inner points. Open drills: hydrostatic vs
  lensing masses, nu-function choice, w0-wa parametrisation of the DESI signal, energy conditions vs Big Bang singularity.

- CONVENTION DRILLS (conventions/DRILLS.md, Coalesce: 'find a better equation for each'): D1 gas-only galaxy points ->
  pattern independent of mass-to-light. D2 galaxies' own curve instead of assumed nu -> clusters x2.60 inner / x1.54 outer
  (unchanged). D3 free-bin dark energy (Pantheon+ and Union3 agree): w ~ -0.9 at z < 0.4 (our law -0.94, zero extra
  parameters), dip to ~-1.5 at z 0.8-1.5 (~2 sigma, 1 of 4 bins, not significant); w0-wa's straight line blends the two.
  D4 Coma lensing masses disagree x2.2 with each other -> stuck. D5 unimodular gravity removes the 1e120 problem and fits a
  grid naturally (fixed cells per volume). D6 singularity theorems need conditions dark energy breaks; a bounce is allowed.

- DEFAULT METHODS ADOPTED (conventions/DEFAULT_METHODS.md, Coalesce approved): (1) gas-dominated galaxy points lead,
  mass-to-light reported at 0.2/0.5/0.8; (2) galaxies' own measured boost curve instead of an assumed formula;
  (3) clusters point by point, no conclusion on a mass-defined boundary; (4) 'only-ever-expanding universes had a
  beginning; a bounce is not excluded' instead of Hawking-Penrose. Cross-checks: free-bin dark energy, lensing masses.

- STUCK ITEMS WORKED (conventions/STUCK_ITEMS.md): S1 nearby dark energy above -1 robust in 8/8 edge choices (our law's
  -0.94); z~1 dip is an edge artefact. S2 law's edge over LCDM survives any host-galaxy step (-5.2 to -5.5). S3 published
  hot-gas bias (0.76-0.95) makes cluster shortfall larger (inner x2.7-3.4). S4 72 collisions (Harvey+2015): unseen mass
  sits with stars (5.8 +/- 8.2 kpc), 7.6 sigma -> Bullet is a population. S5 Starobinsky R^2 1.7-3.0 sigma low vs latest
  n_s (0.975); fine with Planck alone. S6 short-range G, fluid, Planck scale: notes only.

- ITERATION 120 (viewing_angle/, Coalesce: '3-D, 2-D or flat?'): nothing is measured in 3-D; galaxies are deprojected as
  tilted flat disks. Split SPARC by tilt (30-50, 50-70, 70-90 deg): offsets -0.003 / +0.005 / -0.000 dex (+/-0.005),
  scatter 0.138 / 0.146 / 0.137 -> pattern independent of viewing angle (HIT); expected extra scatter at low tilt not seen
  (MISS). Deprojection added to the conventions audit; Bullet is a clean 2-D vs 2-D comparison.

- ITERATION 121 (everpresent/, Coalesce: 'Planck scale as a count, not a constant'): simplest everpresent Lambda
  (Lambda = random walk over past 4-volume / 4-volume): dark energy should be ~x10 today's at z 1.5 and ~1e9x at
  recombination. Meets data (0.5-2x since z 1.5, < 5% of matter at z 1100) in 0.007% of 200000 realisations (~4 sigma).
  Today's SIZE (~1/sqrt(N)) works; the TIME behaviour fails unless past fluctuations are damped >~ x50 (free choice).
  Published versions differ (memory) -- only the basic scaling tested.

- WORKING MODEL (working_model/WORKING_MODEL.md, Coalesce: 'non-conflicting gravity; never put numbers in for what we
  don't know'). Layer 1: Newton + measured relativistic add-ons + measured Lambda push (no cause assumed). Layer 2:
  measured gap tables (galaxies by pull; Sun's column; clusters x1.6-3.4 beyond galaxy curve; collisions: gap on stars;
  early universe). Hold-out: galaxy gap curve built on half of 164 galaxies predicts the other half to x1.40 (0.145 dex)
  vs Newton-visible x2.68 -> predictive, not just descriptive. No dark-matter particle, MOND formula or Planck grid inside.

- EXPEDITION LEG 2 DESIGN (expedition/LEG2_LAB_DESIGN.md): predictions on record using only the measured galaxy gap curve.
  Torsion balance, 90 mg at 2.4 vs 10-20 mm or 1 g at 5 vs 50 mm: if the gap follows the source's own pull, far/near
  signal ratio is x1.9-3.3 Newton's; extra signal 9-14x demonstrated statistical precision, ~1x systematic -> needs ~x3-5
  better systematics. If the gap follows total pull, lab sees x1.00. Quantum version: x~2600 faster entanglement.

- IDEA (Coalesce: '1 bit might be the size of a Planck'): one bit = one fundamental area tile. Prior art: Bekenstein-
  Mukhanov (1995) area steps of 4 ln k l_P^2 (k=2 -> exactly one bit per step); Hod (2001) argued k=3. Holographic tile
  is 4 ln2 l_P^2 ~ 7.2e-70 m^2 (side ~1.7 l_P), so "one bit ~ one Planck area" agrees to within a factor of ~3 in area.
  Falsifiable consequences (not yet run): black-hole area changes in steps -> discrete absorption lines / gravitational-
  wave echoes after mergers (published LIGO searches inconclusive). Caveat: tile size inherits G extrapolated ~30
  decades below tested range. Status: idea logged, no test run, no claim.

- ITERATION 122 (cell_size/, Coalesce: 'measure a bit's size without using Planck'): photon timing from GRB 090510
  (Fermi, 28 GeV photon) and GRB 221009A (LHAASO, 0.2-7 TeV). Only hbar*c and distances used. Reproduced Fermi's 1.19
  (PASS). Regular pixel grid: cell < 1.7e-27 m (diagonal; 9.9e-28 axis) -- a trillionth of a proton, still ~1e8 x
  Planck length. Linear graininess: < 2.0e-36 m (0.12 x Planck length). Expectations E1, E2 HIT. Random Lorentz-friendly
  grid (current model) predicts no delay -> not sized by this test. Correction: LHAASO limits 1.0e20 / 6.9e11 GeV (ML),
  not 1.47e20 / 1.2e12 as quoted earlier from memory.

- IDEA (Coalesce: 'IT is space' -- the bit IS the cell of space; cf. Wheeler 'it from bit'). Tension found: a 1 m ball
  of volume-filling bits with cells <= 1.7e-27 m (iteration 122) holds >= 8.2e80 bits, but the black-hole area bound
  allows only ~1.7e70 bits (factor ~5e10 over; ~1e35 over with Planck-size cells). So either the bits are not
  independent (mostly locked together), or space's bits live on boundaries (holography), or the area bound fails at
  small scales (it rests on G extrapolated ~30 decades). Not tested; logged.

- ITERATION 123 (space_is_bits/, Coalesce: 'test all three avenues'): (T1 locked bits) timing allows locked
  (holographic) cells up to ~0.5 mm, independent-bit cells < 1e-13 m; Hogan's specific locked model < 4e-36 m
  (Holometer); contested image-blurring would give < 2e-40 m. (T2 surface bits, GW250114 ringdown, narrow lines):
  one bit per tile (4 ln2) allowed/untestable; 8 pi excluded (robust over 2-5% tolerance, but allowed if lines are as
  wide as the ringing); 4 ln3 marginal (excluded only at <= 2.4%). (T3 small-scale breakdown) area law holds (4.4
  sigma); BEC analog ~2e32x more grainy still thermal; G tested only to 39 um. Expectations: T1 HIT, T2 half MISS
  (tests down to alpha ~4, better than expected), T3 HIT. Correction: area rule's G is horizon-scale, not 1e-35 m.

- IDEA (Coalesce: 'particles are different processing capacities of the universe'). Established link: Margolus-Levitin
  max operations/s = 2E/(pi hbar) -> electron 4.9e20/s, proton 9.1e23/s; photon: no rest clock. Intuitive SR reading:
  fixed 'spacetime speed budget' split between moving and internal ticking (d tau/dt = sqrt(1-v^2/c^2)). Neutrino
  oscillation = evidence of internal clocks (needs mass). Picture: particles as patterns (gliders) on the bit-grid.
  To be more than relabelling it must predict: (a) gravity follows processing -> equivalence tests require processing
  proportional to energy to ~1e-15 (MICROSCOPE); (b) mass ratios from 'program' structure (no derivation exists;
  numerology risk, e.g. Koide); (c) max processing per cell -> grid shows at ~1e11-1e12 GeV, near LHAASO limits and
  the highest cosmic-ray energies (~3e11 GeV). Not tested; logged.

- IDEA (Coalesce: 'particles read and interpret the bit plane; different capacity -> slightly different behaviour;
  antiparticles = null/opposite action'). Feedback: capacity ~ mass, interpretation ~ charges/couplings; reading must
  also be writing (momentum conservation; active = passive mass). Existing measurements from memory, to verify before
  testing: free fall identical to ~1e-15 (MICROSCOPE); quantum phase does depend on mass (neutron interferometry, COW
  1975); antihydrogen falls down (ALPHA-g 2023, ~0.75 +/- 0.2 g); proton/antiproton charge-to-mass equal to 16 ppt
  (BASE 2022); CP violation = small measured particle/antiparticle difference (kaons, B mesons). Antiparticle as the
  pattern read backwards in time (Feynman-Stueckelberg). Discussion only; tests next.

- IDEA (Coalesce: 'reading/writing the bit plane could explain why particles can't share a position' = Pauli
  exclusion). Feedback: only fermions exclude; bosons pile up (lasers, BEC) -> in processing terms fermions take an
  exclusive write lock, bosons share. Exclusion is per quantum state (two electrons share a place with opposite spin).
  Math already reads as 'two identical writes cancel to null' (psi - psi = 0) vs bosons reinforce (psi + psi).
  Capacity link already measured: degeneracy pressure ~ hbar^2 n^(5/3) / m -> low-capacity (light) particles have
  bigger footprints and push harder (white dwarfs held by electrons, neutron stars by neutrons; Chandrasekhar limit).
  Open: mechanism for spin-1/2 = lock vs spin-1 = share (standard answer: spin-statistics theorem); paired fermions act
  as bosons (Cooper pairs, helium-4). Tests: Pauli-violation searches (e.g. VIP-2, limits from memory ~1e-30 level,
  verify). Discussion only.

- ITERATIONS 124-126 (readers/, Coalesce: 'test all, learn from each'). 124 LOCK LEAK: leak = (cell/footprint)^k;
  electrons (VIP-2) need cells < 2.6e-54 m (k=1) / 1.0e-33 m (k=2); nucleons (Borexino) < 4.3e-46 m even for k=2;
  leak must fall at least as the 3rd-5th power -> lesson: exclusion is exact, built into the pattern's shape
  (psi - psi = 0), not a busy signal. 125 CAPACITY IN READING: alpha from h/m(Cs), h/m(Rb) vs electron g-2: Cs +1.75e-9
  (3.9 sigma), Rb -5.8e-10 (2.2 sigma) -> opposite signs -> no single capacity law (inconclusive with 2008 reference);
  Cs-Rb 5.5 sigma tension not an anomaly by our rules (2 labs, unconfirmed). Lesson: capacity enters only as h/m to
  ~1e-9. 126 ANTI-READERS: masses equal to 6e-19; CP asymmetry vs mass rho +0.50/+0.70, not significant (low power);
  measured CP difference 1.2e-19 vs needed 6.1e-10 -> short ~5e9 (measured gap). All pre-registered expectations HIT.

- ITERATION 127 (readers/, Coalesce: 'break the formula down to find WHY there is a gap'): the 5e9 gap is almost
  entirely the creation-temperature premise: measured bias / T^12 suffices at ~16-18 GeV, fails by 1e11-1e12 at
  131-160 GeV. That timing rests on sphalerons (never directly observed; switch-off from lattice). Running masses
  enlarge gap x60; 'zero start' (inflation) and 'out of balance' (lattice crossover) are the other load-bearing
  premises; the T^12 formula is invalid where it would succeed. Expectations HIT. Lesson: the gap measures premises.

- ITERATION 128 (readers/, Coalesce: 'apply this to classical physics: creation at 16-20 GeV?'). Newton shell
  theorem + heat physics: 16-20 GeV was at ~1 ns. Matter-changing hop barrier 9.0 TeV (measured v, g + theory shape)
  = ~450x heat energy -> hop rate 1e-180 of expansion; hopping needs barrier <= 0.6-0.8 TeV (12-15x lower). Weak rates
  5e13x faster than expansion, nothing freezes out at 16-20 GeV -> in balance. Expectations HIT. Lesson: later
  creation is blocked twice; one block (barrier) rests on an unmeasured theory solution, the other (balance) on
  measured particles only.

- DISCUSSION (Coalesce: 'the slam could be rapid expansion; assume no holes in the wall'). Expansion IS the usual
  slam (it froze the neutron/proton ratio at ~1 MeV -> measured helium ~25%), but at 16-20 GeV processes run ~5e13x
  faster than expansion, so measured contents make it too gentle by ~1e13. No holes (no tunnelling): the wall height
  grows as the universe cools (barrier ~ Higgs field strength); rough estimate wall climbable above ~133 GeV (lattice
  131.7). Windows do not overlap: door open only above ~130 GeV where the tilt is ~1e-21; tilt sufficient only below
  ~16-18 GeV where the door is shut. Gap = factor ~8 in temperature. Rising wall could itself be the slam only if it
  rose abruptly; measured Higgs mass -> gradual (crossover).

- DISCUSSION (Coalesce: 'what if there were no wall at all?'). No wall = matter count changes freely -> (1) any
  surplus is evened out back to zero (free two-way traffic with equal capacity -> balance), so no wall means no
  lasting matter; (2) protons would decay today. Measured: proton lifetime > ~2.4e34 yr (Super-K p -> e+ pi0, from
  memory; verify), ~1e24 x the universe's age -> a wall exists now. Existence of matter is itself evidence the lock
  is strong today. Pair creation never changes the count (one matter + one antimatter).

- TOPIC (Coalesce: failed stars with planets; dusty-region observation). IC 348 (~1000 ly, ~5 Myr): JWST found two
  new objects ~2 and ~10 Jupiter masses with infrared-excess disks (Luhman & Alves de Oliveira; NASA feature Sep
  2026); no planets detected; masses model-based. St Andrews (Damian, Scholz 2025): 6 of 8 free-floating
  planetary-mass objects have disks; silicate growth/crystallisation. Physics: spin -> disk at any mass; scaled-down
  solar system (cf. Jupiter's moons). Rough: 2 MJ disk ~1% -> dust ~0.06 Earth masses (~5 Moons, similar to the
  Galilean moons' total) -> only small rocky bodies. Pull near such objects >> galaxy-gap regime (Newtonian).
  Candidate population test: disk dust mass vs central mass, stars -> brown dwarfs -> planetary-mass objects; does
  one scaling hold? Also: 2 MJ collapse tests the minimum-fragment (opacity) limit.

- ITERATIONS 129-131 (failed_stars/, Coalesce: 'do both, learn from each; where does the dust come from').
  129 ONE RECIPE: brown-dwarf disks sit on the stars' dust-mass line (L1688 +0.32/+0.09 dex, Lupus +0.23/-0.13;
  fixed 20 K) -> no break; luminosity-scaled temperature lifts BDs +0.5-0.9 dex (convention > effect); my
  'convention B closer' expectation MISSED. 130 FLOOR: crude classical floor 0.14 MJup vs published 3 +/- 1 ->
  reproduction FAILED (x23); post-hoc: floor ~ (radius factor)^-9/4, virial radius gives 5.1, 2/5 gives 1.1 MJup.
  Observed populations stop at ~2-5 MJup (IC 348 2, NGC 1333 deficit below 4-5); JuMBOs disputed; no violation.
  Lesson: observed cutoff now measures the floor better than theory. 131 DUST: stardust = 7-50% of Galactic dust
  (destruction-time convention) -> 50-93% regrown in clouds; Per-Tau supernova bubble swept 0.7-3.4e5 Msun into
  Perseus/Taurus; mm-grain drift 3e4 yr (star), 7e3 yr (BD), 240 yr (2 MJup) vs seen at Myr -> traps required.

- IDEA (Coalesce: 'gravity is pressure against matter; space squeezes; response depends on what matter is made of').
  = push gravity (Fatio 1690 / Le Sage 1748). Strength: shadowing gives 1/r^2 by geometry. Known obstacles: drag on
  orbits (needs pushing agent >> c; Laplace), heating (absorbed momentum -> heat; Maxwell/Poincare), non-additivity
  /shielding (eclipse and lunar-ranging bounds, from memory -- verify), and composition dependence -> MICROSCOPE
  (equal fall to ~1e-15) forces the squeeze to track total mass-energy exactly. Good fit: stars = balance of squeeze
  vs internal pressure (stellar structure already reads this way). Candidate test: turn the measured bounds into
  required properties of the 'squeezing medium'. Discussion only.

- IDEA refined (Coalesce: 'the medium is space/the universe itself; uniform compression is unnoticeable, like we
  don't notice ourselves compressing'). Agreement: uniform pressure produces no force (atmosphere: ~10 t/m^2 unfelt);
  freely falling observers feel nothing (equivalence principle) -- only DIFFERENCES between places are measurable.
  Space-itself version avoids the particle-medium drag/heating objections. Consequence: gravity = the SLOPE of the
  compression made by matter; equal falling forces the squeeze to act per unit energy (not volume, not composition).
  New angle: if the baseline compression is set by the whole universe, departures from Newton should appear where
  the local slope becomes comparable to the cosmic background -- i.e. at accelerations ~cH0/6 ~1e-10 m/s^2, where the
  galaxy gap appears (our boost map organised by acceleration, 0.147 vs 0.265 dex). Falsifiable: if the threshold
  tracks the expansion rate, it should be LARGER in early galaxies (H(z) higher). Candidate pre-registered test.

- ITERATION 132 (compression/, Coalesce: 'proceed' -- threshold vs expansion rate). Own fit (Genzel+2017, 6 gal.):
  no preference. Direct published RAR measurement (Ciocan+2026 MUSE-DARK III, 79 gal., z 0.33-1.44): a(z~1) =
  2.38e-10 -> constant threshold excluded 4.4-24 sigma; H(z)-scaling fits with SPARC anchor (+0.6 sigma) but too slow
  with survey's own anchor (9.5 sigma, 'faster than H(z)'). Tully-Fisher zero points conflict (Ubler evolves
  non-monotonically; MUSE-DARK II none) -> gas convention. By our rules: promising, not established (one survey,
  same-team tension). Expectation partly MISSED (did not anticipate a strong direct measurement).

- QUESTION (Coalesce, Nov 29 2026: 'have we accounted for the inward twisting of space and time in clusters and
  galaxies?'). Twisting = frame dragging (gravitomagnetism): covered in iteration 97 for clusters (~1e-5 of needed);
  galaxies: (v/c)^2 = 4.4e-7 (200 km/s); clusters 1.1e-5 to 2.2e-5; needed +100-400%. Time part (clock-rate depth
  Phi/c^2): galaxy 2.5e-7, cluster 2.2e-5 (Aharonov-Bohm brainstorm). Literature claims that full GR frame dragging
  explains rotation curves (Balasin-Grumiller; Crosta et al.) are rebutted: Glampedakis & Jones (arXiv 2303.16679)
  'loss of the correct relativistic scaling'; Costa & Natario (arXiv 2510.07403): corrections ~1e6 too small, any
  gravitomagnetic field big enough would give wrong lensing, non-linear terms worsen the gap. Not yet done by us:
  an explicit check of those exact solutions; the earlier verdict (excluded) stands.

- IDEA (Coalesce, Nov 30 2026: 'syringe: universe = barrel, matter = plunger, the vacuum = dark matter?').
  Physics: the pull-back is OUTSIDE pressure pushing, not the vacuum pulling; force = outside pressure x area,
  independent of how far the plunger is drawn; once the plunger leaves the barrel, pressures equalise -> no force.
  Mapping: extra pull = 'the rest of the universe pushing' -> links to compression idea and iteration 132 (threshold
  tracking the cosmic background). Checks: (1) constant-force version predicts rising rotation curves (v^2 ~ a r),
  observed flat (extra acceleration ~1/r) -> plain syringe force wrong shape; (2) 'detachment' predicts an abrupt
  end of the extra pull at large distance -> weak-lensing RAR (Brouwer+2021, attached) shows it continuing to ~Mpc;
  testable for a cutoff; (3) collisions: extra pull stays with stars (Bullet, 72 collisions) -> 'vacuum' moves with
  the plunger; (4) dark energy is the true negative-pressure (syringe-like) component but its gravity repels.

- IDEA (Coalesce, Nov 30 2026: syringe fates). Pulled back -> recollapse (heats up as it shrinks: Big Crunch);
  slows near the end -> coasts toward a halt; dislodged -> runs on, cools forever (heat death), and 'c might increase'.
  Measured now: expansion accelerating; DESI DR2 hints dark energy weakening (our law: nearby w ~ -0.9) -> fate is an
  extrapolation, not a measurement. Varying c: only dimensionless combinations are measurable; fine-structure
  constant stable (atomic clocks, Oklo, quasar absorption, CMB -- limits from memory, verify) -> any c change must be
  hidden by matching changes in charge/hbar, or be tiny. Candidate tests: our law's future (does it turn negative?),
  alpha vs temperature/epoch (CMB ~0.3%, BBN ~%).

- IDEA (Coalesce, Nov 30 2026): (1) after a total collapse there is no heat and no cold -- temperature needs
  something to carry it; note an accelerating 'empty' universe still has a horizon temperature (~1e-30 K, de Sitter).
  (2) a light-speed change would spread from the 'plunger end' at finite speed, not everywhere at once -> local c
  unchanged, change strongest toward the edge -> predicts DIRECTION-dependent constants. Existing test: claimed
  fine-structure 'dipole' across the sky (Webb et al. 2011, ~4 sigma, Keck vs VLT) vs later null results with
  better-calibrated spectrographs (ESPRESSO) -- from memory, verify. Candidate test: compile alpha by sky direction,
  check for a dipole and its alignment with the matter dipole / iteration-111 direction.

- ITERATION 133 (plunger_end/, Coalesce: 'proceed' -- is there a plunger end?). CORRECTION: earlier replies said
  iteration 111 found a sky direction; it did not (its 'direction' was how the Amati relation is written). Fine-
  structure dipole (King+2012, 9.7 ppm, 4.1 sigma) EXCLUDED by ALMA sightlines (PKS 1830-211 predicts +7.2, measured
  |d|<0.55; B 0218+357 predicts -7.7, measured |d|<1.5); ESPRESSO/HARPS on HE 0515-4414 not decisive. Alignment:
  alpha axis 51-85 deg from matter dipoles, CMB asymmetry, our motion; matter dipoles follow our motion (28-45 deg).
  No common end (chance ~0.8). Expectations HIT. Lesson: any edge-spread change in light speed < ~1e-6 here.

- IDEA (Coalesce, Dec 1 2026: 'Big Bang as a spherical door that opened all around at once'). Two readings:
  (a) a shell opening outward from a centre = explosion into pre-existing space -> centre and edge; off-centre
  observers see a direction-dependent expansion and CMB; iteration 133 found no special axis -> we would have to sit
  near the centre (Copernican tension); (b) a door at every point at once = standard expansion. Either way 'at once'
  is the horizon problem: regions that never exchanged signals opened in step to 1e-5 (CMB). Historical answers:
  inflation, or a faster early light speed (Moffat 1993; Albrecht-Magueijo 1999) -- ties to Coalesce's light-speed
  idea. Candidate tests: how close to a centre we must be (CMB/Hubble-dipole limits); what VSL would leave behind.

- IDEA (Coalesce, Dec 1 2026): 'even a spherical beginning needs two parts: a dot within a dot (inner = Big Bang,
  outer = expanding universe)'. Readings: (1) time: looking out = looking back, so the inner dot appears as the
  OUTERMOST shell of every observer's sky (the CMB); (2) literal space: a surviving inner core = a centre -> we would
  see it in one direction and feel its pull toward one point (shell theorem) -> not seen; (3) two phases: our
  universe as a cooled region inside/around a still-hot state (bubble pictures, black-hole cosmology); shell theorem:
  an outer shell exerts no pull inside it -> undetectable gravitationally, consistent with 'uniform compression
  unnoticeable'. Discussion only.

- IDEA (Coalesce, Dec 1 2026): 'the Big Bang released matter into pre-existing empty space; resistance is strongest
  near the origin and weakens outward, making it SEEM that expansion speeds up'. Mapping: (1) matter released into
  existing flat space = Milne's kinematic universe (1930s): free expansion gives v = r/t (Hubble's law) automatically,
  and with relativity every particle sees itself at the centre (no special-centre problem). (2) outward-weakening
  resistance = expansion rate varying with distance from an origin = 'void/LTB' class; can mimic supernova dimming
  without dark energy, but needs us near the centre and is constrained by distant clusters' motions (kSZ), CMB, BAO
  (from memory, verify). (3) 'Hubble friction' already damps motions relative to the flow. Key distinguishing
  prediction: acceleration as a SPATIAL pattern (only near-centre observers see it; others see a lopsided sky) vs
  TEMPORAL (everyone sees it). Free-profile danger: a resistance curve can fit anything -> pre-register a 1-parameter
  law. Our iterations 92-93 excluded plain no-dark-energy universes with SN+BAO+CMB.

- ITERATION 134 (resistance/, Coalesce: release into existing space, resistance weakening outward; 'test to
  understand'). Pantheon+ shape only. Milne (pure release) +51.6 vs LambdaCDM. Outward-weakening resistance makes it
  WORSE at every strength (nearby matter held back -> looks like deceleration). Exploratory reversed resistance
  (strong far out) reaches +12.1 but loses with 2 extra knobs (BIC +19). Expectations Q2, Q3 MISSED. Lesson: a spatial
  'speed-up' needs far matter held back more than near matter -- the reverse of the picture.

- IDEA (Coalesce, Dec 1 2026): 'heat from the Big Bang made a denser, rougher early environment; perhaps light was
  slower then'. Feedback: (1) yes -- for 380,000 years light was trapped in a hot plasma fog (random walk, effective
  outward speed << c; like light leaving the Sun's core) and matter was held back by radiation drag; this real early
  resistance is what shapes the CMB ripples and galaxy-spacing pattern. It acts in TIME everywhere, not around a
  centre, and ended ~13.8 Gyr ago, so it cannot shape the supernova-era curve (iteration 134). (2) true slower c:
  only dimensionless combos are testable; our earlier varying-constants CMB fit found electron mass at recombination
  1.0099 +/- 0.0049 (2 sigma, not decisive) -- the kind of shift a changed atomic scale would show. Note: earlier
  'faster early light' solved the horizon puzzle; 'slower' would worsen it -- the two cannot both be the fix.

- IDEA (Coalesce, Dec 1 2026): 'the universe behaves like a shear-thickening fluid'. Feedback: iteration 134 tested
  POSITION-dependent resistance, not RATE-dependent. Shear-thickening = resistance grows with deformation rate; the
  expansion rate H was highest early -> strongest resistance early/far -> the direction the exploratory reversed run
  preferred (+12 vs +52). Cosmology has this: bulk-viscous fluids; in GR viscous pressure -3*zeta*H is negative and
  can ACCELERATE expansion; rate-dependent zeta ~ H^n (n > 0 thickening). Known pressure: structure growth limits
  viscosity (from memory, verify). Links: iteration 132 (threshold tracking H) as a rate-response. Tension to note:
  the galaxy extra pull appears at LOW accelerations (thinning-like) while cosmology would want thickening.
  Candidate pre-registered test: zeta ~ H^n fit to SN (+ BAO shape), growth check.

- RESEARCH (Coalesce, Dec 1 2026: where/why does a shear-thickening fluid become diluted or inconsistent?).
  Lab facts: (1) thickening only above a critical packing fraction (~0.5-0.55) -> on/off with concentration;
  (2) onset STRESS threshold (frictional contacts form above it; Wyart & Cates); (3) needs CONFINEMENT: dilation
  frustrated by boundaries/surface tension; remove normal stress -> no thickening (Brown & Jaeger; Fall et al.);
  (4) shear-induced MIGRATION: particles drift from high- to low-shear regions (Leighton & Acrivos 1987) -> sheared
  zones dilute, quiet zones concentrate; (5) above jamming, flow must be inhomogeneous: shear BANDS / fracture.
  Mappings: (3) -> needs an 'outer dot'/barrel; (4) -> galaxy cores (high shear) dilute, quiet outskirts thicken:
  could reconcile 'extra pull at low accelerations' with a THICKENING medium. Candidate test: does the galaxy boost
  depend on SHEAR RATE (r dOmega/dr) beyond acceleration? (SPARC). Speculative; discussion only.

- ITERATION 135 (shear_migration/, Coalesce: 'proceed' -- shear-induced migration test). SPARC (official table via
  public GitHub mirror), 2621 points / 163 galaxies. At fixed visible-matter pull, residuals vs shear: observed-curve
  shear rho +0.037 +/- 0.044, visible-matter shear -0.051 +/- 0.048 (opposite signs), low-minus-high shear ~0.01 dex.
  No shear effect (< ~0.03 dex). Expectation HIT. Lesson: extra pull tracks acceleration only; migration does not
  rescue the thickening picture in galaxies.

- ITERATION 136 (viscous_universe/, Coalesce: 'proceed' -- shear-thickening universe). Matter-only viscous universe,
  zeta ~ H^n, SN + DESI BAO shape. Thickening (n > 0) fails (+70 to +881); constant +36; thinning fits: n = -1 is
  EXACTLY LambdaCDM (constant negative pressure); free n = -0.75 +/- 0.1, delta chi2 -3.3 (BIC: no preference).
  Expectations E1, E3, E4 HIT; E2 MISSED. Lesson: cosmos acts SHEAR-THINNING, like galaxies (extra pull at low
  accelerations) -> both scales point to thinning; dark energy re-readable as a property ('stickiness ~ 1/rate').

- DEFINING THE FLUID (Coalesce, Dec 1 2026: 'what is this fluid -- a superfluid? made of what? what conditions?').
  Numbers from iteration 136 best fit: stickiness today ~8e7 Pa s (like pitch); but at cosmic density this means
  momentum carried ~0.2 x (light speed x Hubble length) -> any 'particle' carrier would need a free path ~0.7 of the
  observable universe -> NOT an ordinary gas/liquid of colliding particles. (A first estimate omitted c^2 and gave
  8.6e-10 Pa s; corrected before reporting.) Superfluid: zero viscosity in its flowing part -> opposite of sticky;
  superfluid dark matter (Berezhiani-Khoury) is a new particle -> conflicts with our no-made-up-entities rule.
  Best rule-consistent candidate: space/vacuum itself -- the n = -1 case IS a constant vacuum tension (Casimir shows
  the vacuum has measurable properties); thinning = structure that builds when calm and breaks when stretched fast
  (ketchup/paint), in grid language: links between cells. Status: an interpretation, not a detection (many fluids
  give the same expansion). Identifying tests: clumping/sound speed (growth data), heating (entropy), same rule for
  galaxies.

- ITERATION 137 (one_medium/, Coalesce: 'proceed' -- one medium for both?). Bridge extra stress ~ rate^(n+1).
  Galaxy deep slope 0.515 +/- 0.067 (n_gal -0.49) vs cosmic n -0.75 +/- 0.10: 2.2 sigma apart; threshold growth
  to z = 1 predicted x1.15-1.33 vs measured x1.98 +/- 0.43 (1.5-1.9 sigma). Compromise n ~ -0.6 within ~2 sigma
  of all three. Expectations HIT. Lesson: one thinning medium strained, not excluded.

- IDEA (Coalesce, Dec 1 2026: 'would we find pockets of no fluid, like air bubbles in water?'). If the medium is
  space itself, 'no fluid' = no space (a hole, not a bubble); the physical analogue is a pocket in a DIFFERENT
  STATE (vapour bubble): vacuum-bubble nucleation (Coleman 1977); searches for bubble-collision marks in the CMB
  found none (from memory, verify). Our medium is under TENSION (negative pressure) -> liquids under tension
  cavitate; in a thinning medium the weak spots are where stretching is fastest -> cosmic voids (expand faster) =
  natural thinner pockets. Galaxy scale: NGC 1052-DF2/DF4 appear to lack extra pull (van Dokkum 2018/19); standard
  readings: stripping, distance error, MOND external-field effect. Candidate tests: population of 'pull-free'
  galaxies vs environment; expansion inside large voids; (iteration 104 found only a mild anomaly alignment).

- ITERATION 138 (pull_free/, Coalesce: pockets of thinned medium). Published pull-free galaxies: robust ones (DF2,
  DF4, DF9; FCC 224/240; NGC 1277) all in groups/clusters/collision trails with interaction evidence; isolated claims:
  AGC 114905 and Guo+2020 not robust (face-on/line widths, rebutted); Mancera Pina gas-rich UDGs (incl. 33-66 deg)
  isolated and unrebutted but ONE team. Verdict: inconclusive, leaning stripping; pockets not supported. Only open
  door: isolated gas-rich ultra-diffuse dwarfs (needs an independent team).

- LITERATURE (Coalesce, Dec 1 2026): Chandrasekaran (Stanford), 'An algebraic quantization of gravity from the null
  cone', arXiv 2611.34924 (dated Nov 23, posted Nov 25 2026; unreviewed; built with GPT-6 Astra). Vacuum GR quantised
  inside causal diamonds bounded by light cones; finite amplitudes; bounded region -> FINITE-dimensional state space
  and DISCRETE area; recovers Bekenstein-Hawking entropy + Sen's log correction; ER=EPR (connected space =
  entangled disconnected pieces); semiclassical Einstein eqs at one loop. No matter, no cosmology, no testable
  predictions; critiques (Oppenheim: canonical-quantisation problems remain; Woit; Farmer). What we can borrow:
  (1) causal diamonds as Lorentz-friendly 'cells' (fits iteration 122: regular grids constrained, random/Lorentz-
  friendly cells not); (2) discrete area -> a predicted tile size for iteration 123's ringdown test, if the spacing
  is given; (3) entanglement links as the microscopic 'links between cells' of the thinning medium (iteration 136);
  (4) nested diamonds as a precise 'dot within a dot'. Nothing yet on the missing pull or dark energy.

- CHECK (Dec 1 2026): does Chandrasekaran 2611.34924 give an area step size for iteration 123's ringdown test?
  Read all four parts of the paper (via fetch summaries): NO. The area is written as 4 G hbar s; the diamond's state
  space is finite (so area takes finitely many values, eq. 5.40), but no spacing or degeneracy formula is given;
  boosts shift area by 8 pi G hbar k with CONTINUOUS k; Appendix D.3 leaves discrete-vs-continuous open in an
  interval; no ringdown/echo/Hawking-line predictions. Entropy S = A/4G hbar + (257/90) log(A/4G hbar) + ... with a
  matched coefficient 106/45. Lesson: two kinds of discreteness -- an evenly spaced LADDER (Bekenstein-Mukhanov,
  gives comb lines testable by ringdowns) vs a finite but IRREGULAR set (no comb). The paper gives the second ->
  iteration 123's test does not apply. It does side with SURFACE counting (states ~ exp(area/4G)), i.e. option 2 of
  the volume-vs-area bit puzzle. No data test possible from it yet.

- ITERATION 139 (does_it_clump/, 'proceed'). If iteration 136's stickiness belonged to a clumping fluid: damping
  2e4-2e8 x expansion today on cluster-galaxy scales (3e1-3e5 at z = 10) -> lumps freeze -> galaxies/clusters could
  not form -> EXCLUDED. Smooth reading (property of space): SDSS DR16 growth shape chi2 3.35 / 2.83 / 2.31 (n = -1,
  -0.75, -0.5) -> no discrimination; needed sigma8 0.854 / 0.874 / 0.900 -> next discriminator vs CMB/lensing sigma8.
  Expectations HIT. Lesson: the medium must be smooth -- a property of space, not stuff.

- ITERATION 140 (clumpiness/, 'proceed'). CMB-normalised (Planck early values, H0 from theta), smooth tension w(a)
  from n: LambdaCDM H0 67.3 Om 0.315 sigma8 0.811 growth chi2 4.3; n=-0.75 H0 64.7 Om 0.342 sigma8 0.784 chi2 6.3;
  n=-0.5 H0 61.9 Om 0.373 sigma8 0.755 chi2 9.5. S8 ~0.83-0.84 all (lensing ~0.77, from memory). Bug fixed (w set
  before H0 solve). Lesson: with the early universe tied in, thinning is pushed back toward constant tension; the
  galaxy-preferred -0.5 disfavoured; single-medium bridge (137) more strained.

- IDEA (Coalesce, Dec 1 2026: 'two or more fluids, like oil and water'). Take: attractive because iterations
  137/140 split the cosmos (near-constant tension) from galaxies (thinning ~-0.5). Oil-and-water specifics: phases
  SEPARATE into domains with interfaces carrying surface tension; one phase can 'wet' matter. Risks: doubling knobs;
  a second phase that clumps with matter and pulls is dark matter by another name unless it is a STATE of space
  switched on by low acceleration; cosmic domain walls are strongly constrained (wall energy). Distinct predictions:
  (1) environment dependence of the galaxy extra pull (voids vs walls) -- Chae+2021 (attached by Coalesce) finds
  the external-field effect >4 sigma, ~0 in an underdense region and ~2x median near the Great Wall/Perseus-Pisces;
  (2) sharpness of the transition at the threshold (phase separation -> sharper than the smooth RAR?);
  (3) interface signatures (lensing/CMB edges). Discussion only.

- SURVEY (Coalesce, Dec 1 2026: 'what behaves like a fluid but isn't, with both characteristics?'). Requirements so
  far: cosmic near-constant, smooth tension (136, 140); galaxy extra response at LOW drive, set by acceleration only
  (135), smooth transition over ~1 decade; no clumping (139); environment dependence (Chae+2021). Candidates:
  granular media (rate-independent friction stress; non-local 'cooperative' flow), soft glassy / yield-stress
  materials (foams, emulsions = oil+water, pastes: solid-like below a yield stress, shear-thinning above; flow nearby
  FLUIDISES quiet regions), liquid crystals (ordered, anisotropic -- cf. khronon/aether fields; AeST excluded earlier),
  magnetised plasma (tension along field lines), spin systems (domains; cf. Chen spin glasses), superfluids
  (two-fluid; needs a new particle). Best match: yield-stress/soft glassy class -- constant yield stress ~ cosmic
  tension; solid-like extra stiffness below threshold ~ galaxy extra pull; non-local fluidisation ~ environment
  effect. Novel predictions to pre-register: (a) boost reduced by the MOTION/'noise' of neighbours, not only their
  static pull (differs from MOND's external-field effect); (b) AGING: systems disturbed by collisions lose extra pull,
  then recover over time (DF2/DF4 trail, young tidal dwarfs lacking it, Lelli 2015) -> older remnants should regain it.
  Guard against curve-fitting: choose the class first, derive new predictions, then test.

- ITERATION 141 (aging/, 'continue'). Young tidal dwarfs (0.36-1 Gyr): dyn/bar ~1; NGC 1052 trail (collision ~8 Gyr
  ago; DF2 ~1.3, DF4 ~1, DF9 ~0.6) and FCC 224 (~10 Gyr, collision origin proposed): still ~1 -> no recovery within
  8-10 Gyr -> aging prediction FAILS (expectation HIT). Yield-stress analogy keeps only its static features.

- ITERATION 142 (busy_neighbours/, 'proceed'). Chae+2021 Tables 2-3 (101 galaxies): fitted external effect vs static
  environmental pull: Spearman +0.03; ratio falls with busyness (-1.8/-2.2 sigma) but that is a noise/ratio
  artefact. No foam-like excess. Expectation 'no rise' HIT, 'flat' MISSED. Lesson: per-galaxy fits too noisy; need
  region grouping + neighbours' velocity dispersions (group catalogue) to test motion vs pull.

- IDEA (Coalesce, Dec 1 2026: 'opposite view: no medium -> constant acceleration, no pushing or pulling').
  Notes: no forces -> constant VELOCITY (zero acceleration), Newton's first law. Einstein: free fall IS force-free
  motion along straight paths in curved spacetime -- no push or pull felt (equivalence principle); geometry plays
  the medium's role. Newton (letter to Bentley, 1693) called action at a distance without a medium an absurdity.
  Cosmic 'no medium' = coasting (Milne) universe: tested, +52 on SN shape (134), fails BAO/CMB badly (93). Local
  'no medium' = no gravity -> contradicted by falling objects; regions without extra pull not found within lensing
  reach (~Mpc). Convergence: no separate stuff, but space itself has properties (geometry) -- matches iteration 139.

- NOTE (Coalesce, Dec 1 2026: two electrons side by side). Repel electrically (~4e42 x their gravitational
  attraction); spin magnets and exclusion add. Medium lessons worth keeping: in a crystal, electrons can ATTRACT
  (Cooper pairs; lattice distortion mediates) and in a plasma their repulsion is SCREENED beyond the Debye length
  -> a medium can weaken, cancel or even reverse a force. Analogy for a space-medium producing extra pull.

- ITERATION 143 (screening/, 'proceed'; KiDS lensing attached by Coalesce). Pre-registered: no screening preferred;
  L > 22 Mpc (17-34 for masses x0.5-x2); short screening (<= 2 Mpc) excluded by 130-1100 in chi2. Model crude
  (chi2 161/60). Post-hoc inner cuts: finite L ~6-13 Mpc preferred at 2.1-3.7 sigma, L > 4-7 Mpc -- a flag only
  (cut-dependent, crude model). Lesson: any medium 'range' >= ~4-20 Mpc; possible slow outer decline to test with
  deprojected profiles (Mistele+2024).

- ITERATION 144 (screening/, 'proceed'). KiDS lensing RAR deep slope: standard 0.542 +/- 0.024 (matches SPARC 0.515);
  lowest half 0.70 +/- 0.08 (+2.7 sigma); with B21 hot gas 0.87 deep, 1.28 lowest half; dwarfs 0.44 +/- 0.10.
  Screening not claimed (rule needs > 3 sigma in both). Expectation MISSED (steepening seen). Lesson: the farthest
  extra pull hinges on uncounted ordinary hot gas around galaxies -- next: compare B21's hot-gas assumption with
  measured circumgalactic gas (X-ray/SZ/FRB).

- ITERATION 145 (hot_halo/, 'proceed'). B21 hot gas = M*, cut at ~100 kpc. Measured total hot halo gas (MW X-ray 0.7,
  Planck SZ 1.5, ACT SZ 4.2, eROSITA ~2.2, FRB ~1.5 x M*; median 1.5) -> at the 1-3 Mpc radii of the weakest-pull
  points, measured >= assumed -> hot gas explains the steepening (VIABLE). Inside 100 kpc measurements are 0.2-0.7x.
  Expectation MISSED. Lesson: no screening needed; extra-pull reach unbounded within data; large-radius pull
  estimates hinge on the hot-gas count (X-ray vs SZ disagree x3-6).

- ITERATION 146 (red_blue/, 'proceed'). KiDS lensing by colour: K_red/K_blue = 1.77 +/- 0.12 (6.3 sigma, matches
  B21). Hot gas needed around red galaxies ~6.8 x M* (headline; 4.3-15 range) > measured -> NOT explainable by hot gas
  alone. Expectations MISSED. Open ordinary-matter routes: heavier stars in ellipticals (IMF) + hot gas; clustering
  of red galaxies. Sharpest open test of 'extra pull set by acceleration only'.

- ITERATION 147 (red_blue/, 'proceed'). Required 6.0-7.8 x M* for red; measured heavier stars 1.3-1.5x + red hot gas
  1.8-2.5x = 3.1-4.0 -> INCONCLUSIVE by rule. Independent reanalysis (Mistele+2024): stricter isolation + ETG masses
  x1.4 + hot gas -> no ETG/LTG difference to ~1e-14. Lesson: red/blue gap mostly neighbours + ordinary mass;
  'acceleration only' not overturned.

- IDEA (Coalesce, Dec 1 2026: 'grid cells at the very centre of a black hole would never feel stress'). Notes:
  (1) net PULL is zero at a centre (shell theorem; Earth's core g = 0) but PRESSURE/compression is maximal there
  (Earth ~360 GPa); (2) in Einstein's black hole the centre r = 0 is a future MOMENT, not a place -- nothing can sit
  there; tidal stretch grows without bound; (3) if cells have a minimum size, collapse stops at one-cell density ->
  'regular' black holes (Bardeen, Hayward), gravastars, Planck stars: the core is a patch of UNIFORM vacuum tension
  (de Sitter) -- tidal stress vanishes at the centre, matching the intuition; same kind of tension as the cosmic
  n = -1 case (iteration 136). Tests are hard (core hidden): echoes (none, 123), shadow size (tiny), evaporation
  end-states. Discussion only.

- IDEA (Coalesce, Dec 1 2026): packed cells spring back once no more room -- violently or smoothly depending on how
  many layers -- with no loss of data. Matches 'Planck star' / black-to-white-hole bounce (Rovelli & Vidotto 2014;
  Haggard & Rovelli 2015): information preserved. Real precedent one level down: core bounce in core-collapse
  supernovae (neutron 'lock' stiffens, rebounds, launches the shock; SN 1987A neutrinos). Bounce delay seen from
  outside ~ M^2 in Planck units (factor unknown): ~1e25 yr for a Sun-mass hole; holes of ~6e22 kg (Moon mass) would
  bounce about now -> short bursts with distinctive distance dependence (Barrau et al.) IF such small primordial
  holes exist (not established). Tests: bursts, echoes (none, 123). Discussion only.

- ITERATION 148 (bounce/, Coalesce: 'which black holes are close to max stacking?'). Closest = lightest. Bounce delay
  (k=1): p=1 microseconds-hours (EXCLUDED: Gaia BH3 33 Msun survived ~12-13 Gyr -> p >= 1.54); p=2: >= 1e26 yr for all
  known holes; p=3: >= 1e64 yr. At p=1.54 a 3 Msun hole bounces after ~0.3 Gyr -> old light holes would tighten the
  bound. Bouncing now (p=2): ~6e22 kg primordial holes only. Expectations HIT.

- IDEA (Coalesce, Dec 1 2026: test spring-back with smaller bodies where the bounce is milder). Packing ladder with
  measurable stiffness/bounce: white dwarfs (electron lock; Chandrasekhar ~1.4 Msun; heaviest ~1.35), neutron stars
  (neutron lock + nuclear forces; heaviest pulsars ~2.1-2.35 Msun; NICER radii ~12-13 km), supernova core bounce
  (SN 1987A neutrinos), neutron-star merger remnants (kHz ringing, not yet detected). These test 'max packing ->
  spring back' at electron/nuclear levels and agree with standard physics; the grid level (if cells ~Planck) is ~78
  orders denser than neutron-star cores, so they set only weak bounds on grid packing. Candidates for something new:
  'mass-gap' objects (2.5-5 Msun, e.g. GW190814's 2.6 Msun companion, GW230529) and echoes from ultra-compact
  objects (none, 123). Discussion only.

## Iteration 149 (packing ladder: mass gap + the Sun)
- Idea (user): max packing should show slightly in stars as resistance from space's fabric; smaller bodies should show a softer bounce.
- A: mass-gap objects show no pile-up, no tides and no echoes: no evidence for a third class.
- B: extra support in the Sun < 1.2e-2 (neutrinos), <~ 1e-3 (helioseismology).
- Caveat: a packing-scaled resistance is 1e-79 to 1e-92 in stars, so only black-hole cores test it.
- Status: no evidence; idea not excluded in its density-scaled form.

## Iteration 150 (light old black holes)
- NGC 3201 BH (>= 4.53 Msun, >= 10.4 Gyr): bounce delay must scale at least as M^1.574 (was 1.541). p = 2 survives.
- Stellar holes are exhausted as a test; next only primordial-hole bursts.

## Iteration 151 (bounce bursts today)
- p = 2: holes of 6e22-6e23 kg bounce now; natural flash ~0.1-1 mm (sub-mm), up to ~1e47 erg.
- FRBs are not bounces: wavelength is 1000x off, they repeat, and the magnetar link argues against.
- Sub-mm one-off transients are unsurveyed: untested. Primordial holes themselves are unestablished.

## Iteration 152 (summed bounce glow) + discussion
- User: bounce should also make shock waves / resonance, and disturb light and gravity elsewhere.
- Discussion: a spherical bounce makes no gravitational waves (Birkhoff). Asymmetric ones ring at ~1e11 Hz
  (h ~ 1e-25 at 1 kpc, if 1% goes to waves), undetectable. Individual disturbances are negligible.
- Test: the summed glow is capped by the sky backgrounds. Bounced mass <= ~1e-6 to 1e-5 (sub-mm) or ~1e-9 (gamma) of
  critical density. Bounces are a negligible part of the cosmic budget.

## Iteration 153 (packing resistance in the early universe)
- Flat eps: BBN |eps| <~ 6%; CMB < 0.19% (model-dependent).
- Scaled eps = rho/rho_P: 2e-88 at BBN, 2e-115 at recombination; it matters only near the Planck temperature.
- Status of the packing/bounce line (148-153): consistent with all data, but its natural form is untestable with
  current observations.

## Iteration 154 (patchy, magnetism-like medium)
- User: is the medium like magnetism, strong in places, weak or dead in others?
- Literal magnetism is out: it doesn't act on neutral stars, doesn't bend light, and its energy is ~1e9 x too low.
- Patchiness: intrinsic galaxy-to-galaxy spread 0.086 dex (~22%), 9 sigma above zero. That is below the prereg
  'supported' threshold, and confounded by unmodelled systematics.
- Environment: offset vs Chae external field rho = -0.31 (p = 0.005), robust to controls. Weaker extra pull where
  neighbours pull harder.
- This reproduces Chae+2020's external field effect claim on the same data; it is not independent.
- Next: an independent environment measure (e.g., a group catalogue or tidal-field map).

## Iteration 155 (does the extra pull affect light?)
- Light feels the full extra pull: eta = 1.16-1.22 +/- 0.05 (sys range 1.02-1.39). Half (0.5) is excluded at > 10
  sigma. The medium shapes space-time like ordinary gravity.
- Isolated vs all lenses: +1.9 sigma higher in crowds, confounded by neighbours' mass: inconclusive. The low-mass bin
  hints at dimming (-1.4 sigma), not claimed.

## Iteration 156 (inner-ring lensing dimming)
- With neighbour mass removed by geometry: crowded galaxies show -9% in light (-2.3 sigma), strongest in the
  lightest galaxies. This is independent of 154 and points the same way.
- It is degenerate with ordinary hot-gas stripping of satellites (same size, same mass trend).
- Discriminator: isolated equal-mass pairs (strong outside pull, no host).

## Iteration 157 (dimming vs host stripping)
- Groups (Kourkchi & Tully 2017) for 77 SPARC galaxies: satellites are lowest (-0.056 dex vs alone, -1.5 sigma).
- Regression on 50: the external-field term (-2.7 sigma) survives the satellite flag (-1.1 sigma), and the two are
  uncorrelated. This leans toward medium dimming, but is not decisive.

## Iteration 158 (own external field from Kourkchi & Tully groups)
- Own local field (5-10 Mpc) vs Chae's: rho = 0.16. Chae's is dominated by large-scale structure; ours is not.
- Offset vs own local field: rho = -0.11 (p = 0.36); regression -0.2 sigma. NOT confirmed.
- 'Dimming near neighbours' is downgraded. The ~20% galaxy-to-galaxy spread (154) remains, cause open.
- A future test needs an independent large-scale field (peculiar-velocity reconstruction).

## Iteration 159 (falsification: threshold proportional to H(z))
- User asked for extreme prejudice to avoid numerology. Zero-parameter law a = a_loc H(z)/H0.
- FALSIFIED (strict): Jeanneau+2026 bTFR at z~1 is 0.00 +/- 0.06 vs predicted -0.25 (4.2 sigma). The MUSE-DARK RAR
  rise is slower than H(z) (shape -2.5 sigma).
- The constant threshold is also disfavoured (Delta chi2 +28). Evolution, if any, is unresolved and depends on z~1 HI
  gas masses.
- Retired: 'a0 ~ cH0/2pi' as a physical law.

## Iteration 160 (temperature preference)
- User: matter prefers a temperature range; regions may have differed in temperature first, with two-way feedback.
  Feedback later is real (cooling and stellar heating thermostat).
- 160a: Planck allows temperature-first seeds of at most ~3.5-3.9% (uncorrelated), and < 0.1% if linked to density.
- 160b: no hot-vs-cold difference in the extra pull once hot gas is counted (Lelli+2017, Mistele+2024). Clusters are
  recorded but mass-confounded.
