"""PREREG 137: deep low-pull slope of galaxies vs cosmic thinning power; time evolution check."""
import numpy as np, pandas as pd
KPC = 3.086e19
rows = []
for line in open("../shear_migration/data/MassModels_Lelli2016c.mrt"):
    p = line.split()
    if len(p) == 10:
        try: rows.append([p[0]] + [float(x) for x in p[1:]])
        except ValueError: pass
d = pd.DataFrame(rows, columns="gal D R V eV Vgas Vdisk Vbul SBd SBb".split())
d["Vbar2"] = d.Vgas*np.abs(d.Vgas) + 0.5*d.Vdisk**2 + 0.7*d.Vbul**2
d = d[(d.Vbar2 > 0) & (d.V > 0) & (d.eV < 0.1*d.V)].copy()
d["lgb"] = np.log10(d.Vbar2*1e6/(d.R*KPC)); d["lgo"] = np.log10(d.V**2*1e6/(d.R*KPC))
out = []; P = lambda s="": (print(s), out.append(s))
rng = np.random.default_rng(137)
n_cos, n_cos_err = -0.75, 0.10
def slope(df): return np.polyfit(df.lgb, df.lgo, 1)[0]
for cut in (-11.0, np.log10(3e-12)):
    s = d[d.lgb < cut]; gals = s.gal.unique(); groups = {g: s[s.gal == g] for g in gals}
    b = slope(s); boots = [slope(pd.concat([groups[g] for g in rng.choice(gals, len(gals))])) for _ in range(2000)]
    e = np.std(boots); n_gal = b - 1
    P(f"g_bar < {10**cut:.0e}: {len(s)} points, {len(gals)} galaxies; slope = {b:.3f} +/- {e:.3f}")
    P(f"   P1 prediction 0.25 +/- 0.10: off by {(b-0.25)/np.hypot(e,0.10):+.1f} sigma;  MOND-like 0.5: off by {(b-0.5)/e:+.1f} sigma")
    P(f"   P2 n_gal = {n_gal:+.3f} +/- {e:.3f} vs cosmic {n_cos:+.2f} +/- {n_cos_err:.2f}: {(n_gal-n_cos)/np.hypot(e,n_cos_err):+.1f} sigma")
E1 = np.sqrt(0.3*8 + 0.7)
P("\nP3 time evolution of the threshold, z = 1 (E = %.3f):" % E1)
meas, merr = 2.38/1.2, np.hypot(0.055/1.2, 2.38*0.26/1.2**2)
for lab, nn in (("cosmic n = -0.75", -0.75), ("n = -0.5 (galaxy-preferred)", -0.5), ("n = -1 (constant tension)", -1.0)):
    pred = E1**(nn+1)
    P(f"   {lab:30s}: predicted x{pred:.2f}; measured x{meas:.2f} +/- {merr:.2f} -> {(meas-pred)/merr:+.1f} sigma")
open("RESULT_137_numbers.txt","w").write("\n".join(out)+"\n")
