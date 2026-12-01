"""PREREG 135: RAR residuals vs shear (s_obs, s_bar) at fixed baryonic acceleration; galaxy-block bootstrap."""
import numpy as np, pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import spearmanr
KPC = 3.086e19
rows = []
for line in open("data/MassModels_Lelli2016c.mrt"):
    p = line.split()
    if len(p) == 10:
        try: rows.append([p[0]] + [float(x) for x in p[1:]])
        except ValueError: pass
d = pd.DataFrame(rows, columns="gal D R V eV Vgas Vdisk Vbul SBd SBb".split())
inc = pd.read_csv("data/sparc_inclinations.csv", comment="#").set_index("name")
out = []; P = lambda s="": (print(s), out.append(s))
P(f"rows {len(d)}, galaxies {d.gal.nunique()}")
d["Vbar2"] = d.Vgas*np.abs(d.Vgas) + 0.5*d.Vdisk**2 + 0.7*d.Vbul**2
def logslope(r, v, w=1):           # dlnv/dlnr by local fit over +-w neighbours
    lr, lv = np.log(r), np.log(np.abs(v)); s = np.full(len(r), np.nan)
    for i in range(len(r)):
        a, b = max(0, i-w), min(len(r), i+w+1)
        if b - a >= 3: s[i] = np.polyfit(lr[a:b], lv[a:b], 1)[0]
    return s
parts = []
for g, gd in d.groupby("gal", sort=False):
    gd = gd.sort_values("R").copy()
    gd["s_obs"] = 1 - logslope(gd.R.values, gd.V.values)
    vb = np.sqrt(np.clip(gd.Vbar2.values, 1e-6, None))
    gd["s_bar"] = 1 - logslope(gd.R.values, vb)
    parts.append(gd)
d = pd.concat(parts)
ok = (d.Vbar2 > 0) & (d.V > 0) & (d.eV < 0.1*d.V) & d.s_obs.notna() & d.s_bar.notna()
d = d[ok].copy()
d["gbar"] = d.Vbar2*1e6/(d.R*KPC); d["gobs"] = d.V**2*1e6/(d.R*KPC)
lg = lambda gb, a: np.log10(gb/(1-np.exp(-np.sqrt(gb/a))))
fit = minimize_scalar(lambda la: np.sum((np.log10(d.gobs) - lg(d.gbar, 10**la))**2), bounds=(-11, -9), method="bounded")
a0 = 10**fit.x; d["D"] = np.log10(d.gobs) - lg(d.gbar, a0)
P(f"fitted a = {a0:.2e} m/s^2; residual scatter {d.D.std():.3f} dex; points {len(d)} in {d.gal.nunique()} galaxies")
d["bin"] = np.floor(np.log10(d.gbar)/0.2)
def stat(df, col):
    rs, ws, lo, hi = [], [], [], []
    for _, b in df.groupby("bin"):
        if len(b) < 20: continue
        rho = spearmanr(b.D, b[col]).correlation; rs.append(rho); ws.append(len(b))
        q1, q3 = b[col].quantile([1/3, 2/3])
        lo.append(b.D[b[col] <= q1].median()*len(b)); hi.append(b.D[b[col] >= q3].median()*len(b))
    W = sum(ws); return np.dot(rs, ws)/W, (sum(lo) - sum(hi))/W
rng = np.random.default_rng(135)
def analyse(df, label):
    gals = df.gal.unique(); groups = {g: df[df.gal == g] for g in gals}
    P(f"\n{label}: {len(df)} points, {len(gals)} galaxies")
    for col in ("s_obs", "s_bar"):
        rho, diff = stat(df, col)
        boots = []
        for _ in range(400):
            pick = rng.choice(gals, len(gals)); bd = pd.concat([groups[g] for g in pick])
            boots.append(stat(bd, col)[0])
        err = np.std(boots)
        P(f"   {col}: mean within-bin rho = {rho:+.3f} +/- {err:.3f} ({rho/err:+.1f} sigma); "
          f"D(low-shear third) - D(high-shear third) = {diff:+.3f} dex")
    P(f"   shear ranges: s_obs median {df.s_obs.median():.2f} (10-90%: {df.s_obs.quantile(.1):.2f}-{df.s_obs.quantile(.9):.2f}); "
      f"s_bar median {df.s_bar.median():.2f}")
analyse(d, "ALL")
d2 = d[d.gal.map(lambda g: inc.inc.get(g, 0) >= 30)]
analyse(d2, "INCLINATION >= 30 deg")
open("RESULT_135_numbers.txt", "w").write("\n".join(out)+"\n")
