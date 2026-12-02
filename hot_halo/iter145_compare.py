"""PREREG 145: measured hot circumgalactic gas vs Brouwer+2021 assumption (M_hot = M*, isothermal, cut at ~100 kpc)."""
import numpy as np
# (label, hot-gas mass Msun, within radius kpc, stellar mass Msun [assumed where noted], profile slope p in M ~ r^p)
meas = [("Milky Way X-ray (Miller & Bregman 2015)", 4.3e10, 250, 6e10, 1.5),        # MW M* ~6e10 (assumed)
        ("Planck tSZ, 12 L* spirals (Bregman 2022)", 9.8e10, 250, 10**10.83, 1.5),
        ("ACT+Planck tSZ (Das 2023), M* 10^10.9-11.2", 4.73e11, 336, 10**11.05, 1.5),
        ("eROSITA X-ray (Zhang 2024), MW-mass, from f_b 0.12", 0.12*1.5e12 - 10**10.75, 300, 10**10.75, 1.71),  # M_vir 1.5e12 assumed
        ("FRB (Connor 2025): f_gas 0.35 x cosmic, MW-mass halo", 0.35*0.16*1.5e12, 300, 10**10.75, 1.5)]
lines = ["Brouwer+2021 assumed: M_hot = M*, isothermal (M ~ r), truncated at ~100 kpc (so M_hot = M* at all radii > 100 kpc)",
         "lowest-pull lensing points (g_bar < 1e-14) sit at R ~ 1-3 Mpc for these galaxies -> total halo gas is what matters", ""]
lines.append(f"{'measurement':55s} {'M_hot/M* (total)':>17s} {'M_hot/M* inside 100 kpc (scaled)':>34s}")
tot = []
for lab, M, R, Ms, p in meas:
    r_tot = M/Ms; r100 = M*(100/R)**p/Ms; tot.append(r_tot)
    lines.append(f"{lab:55s} {r_tot:17.2f} {r100:34.2f}")
lines.append("")
lines.append(f"total-halo ratio to B21's assumption (=1): {min(tot):.1f} to {max(tot):.1f} (median {np.median(tot):.1f})")
v = "VIABLE" if np.median(tot) >= 0.5 and sum(t >= 0.5 for t in tot) >= 2 else "FAILS" if sum(t < 1/3 for t in tot) >= 2 else "INCONCLUSIVE"
lines.append(f"verdict for explanation (b) at the relevant radii: {v}")
print("\n".join(lines)); open("RESULT_145_numbers.txt","w").write("\n".join(lines)+"\n")
