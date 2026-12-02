"""PREREG 154: galaxy-to-galaxy spread of the extra pull, beyond measurement nuisances; environment correlation."""
import re, numpy as np, pandas as pd
from scipy.optimize import minimize_scalar, minimize
from scipy.stats import spearmanr
KPC = 3.086e19; SH = "../shear_migration/data/"
rows = []
for line in open(SH+"MassModels_Lelli2016c.mrt"):
    p = line.split()
    if len(p) == 10:
        try: rows.append([p[0]] + [float(x) for x in p[1:]])
        except ValueError: pass
d = pd.DataFrame(rows, columns="gal D R V eV Vgas Vdisk Vbul SBd SBb".split())
inc = pd.read_csv(SH+"sparc_inclinations.csv", comment="#").set_index("name")
dist = pd.read_csv("data/sparc_distances.csv", comment="#").set_index("name")
out = []; P = lambda s="": (print(s), out.append(s))
d = d[(d.V > 0) & (d.eV < 0.1*d.V)].copy()
def gbar(df, f=1.0):
    vb2 = df.Vgas*np.abs(df.Vgas) + f*(0.5*df.Vdisk**2 + 0.7*df.Vbul**2)
    return vb2*1e6/(df.R*KPC)
d["gb"] = gbar(d); d = d[d.gb > 0]; d["go"] = d.V**2*1e6/(d.R*KPC)
lg = lambda gb, a: np.log10(gb/(1-np.exp(-np.sqrt(gb/a))))
a0 = 10**minimize_scalar(lambda la: np.sum((np.log10(d.go)-lg(d.gb, 10**la))**2), bounds=(-11,-9), method="bounded").x
P(f"RAR fit a = {a0:.3e} m/s^2 (all points, iteration-135 conventions)")
G = []
for g, gd in d.groupby("gal"):
    if g not in inc.index or g not in dist.index: continue
    Q = inc.loc[g, "Q"]; i = np.radians(inc.loc[g, "inc"]); ei = np.radians(inc.loc[g, "e_inc"])
    if Q > 2 or len(gd) < 5: continue
    r = np.log10(gd.go) - lg(gd.gb, a0); s = 0.8686*gd.eV/gd.V; w = 1/s**2
    dg = np.sum(w*r)/np.sum(w)
    gb2 = gbar(gd, 10**0.11); ok = gb2 > 0
    dML = np.sum(w[ok]*(np.log10(gd.go[ok]) - lg(gb2[ok], a0)))/np.sum(w[ok]) - dg
    sD = 0.4343*dist.loc[g, "e_D"]/dist.loc[g, "D"]
    sI = 0.8686*ei/np.tan(i) if i < np.radians(89.5) else 0.0
    G.append(dict(gal=g, dg=dg, s_stat=1/np.sqrt(w.sum()), sD=sD, sI=sI, sML=abs(dML), n=len(gd)))
G = pd.DataFrame(G); G["s_nuis"] = np.sqrt(G.s_stat**2 + G.sD**2 + G.sI**2 + G.sML**2)
P(f"galaxies used (Q<=2, >=5 points): {len(G)}")
P(f"observed spread of per-galaxy offsets: std {G.dg.std():.3f} dex; median nuisance {G.s_nuis.median():.3f} dex"
  f" (dist {G.sD.median():.3f}, inc {G.sI.median():.3f}, M/L {G.sML.median():.3f}, stat {G.s_stat.median():.3f})")
def nll(p, x=G.dg.values, s=G.s_nuis.values):
    mu, sp = p; v = s**2 + sp**2
    return 0.5*np.sum((x-mu)**2/v + np.log(v))
best = minimize(lambda p: nll([p[0], abs(p[1])]), [0, 0.05], method="Nelder-Mead")
mu, sp = best.x[0], abs(best.x[1]); L0 = best.fun
prof = lambda s: minimize_scalar(lambda m: nll([m, s]), bounds=(-0.5, 0.5), method="bounded").fun
grid = np.linspace(0, 0.3, 601); dl = np.array([prof(s) for s in grid]) - L0
up = grid[np.where((grid > sp) & (2*dl > 4))[0][0]]
lo_idx = np.where((grid < sp) & (2*dl > 4))[0]; lo = grid[lo_idx[-1]] if len(lo_idx) else 0.0
sig0 = np.sqrt(max(0, 2*(prof(0.0)-L0)))
P(f"ML: mean offset {mu:+.3f} dex; INTRINSIC SPREAD sigma_patch = {sp:.3f} dex (2-sigma range {lo:.3f}-{up:.3f});"
  f" zero-spread rejected at {sig0:.1f} sigma")
P(f"    -> pull strength varies between galaxies by ~{(10**sp-1)*100:.0f}% (2-sigma max {(10**up-1)*100:.0f}%)")
# nuisance-inflation check: what if quoted errors are underestimated by 1.5x?
for fac in (1.25, 1.5):
    b = minimize(lambda p: nll([p[0], abs(p[1])], s=fac*G.s_nuis.values), [0, 0.05], method="Nelder-Mead")
    P(f"    if all nuisance errors are {fac}x larger: sigma_patch = {abs(b.x[1]):.3f} dex")
# environment
canon = lambda n: re.sub(r"(\D)0*(\d+)", r"\1\2", n.replace(" ", "").upper())
ch = pd.read_csv("../busy_neighbours/data/chae2021_parsed.csv"); ch["key"] = ch.gal.map(canon)
G["key"] = G.gal.map(canon); m = G.merge(ch.drop(columns="gal"), on="key")
for col in ("logeN_max", "logeN_no"):
    rho, p = spearmanr(m.dg, m[col]); P(f"environment ({col}): N = {len(m)}, Spearman rho = {rho:+.3f}, p = {p:.3f}")
rho, p = spearmanr(m.dg/m.s_nuis, m.logeN_max); P(f"  normalised offset vs logeN_max: rho = {rho:+.3f}, p = {p:.3f}")
P(f"diagnostic: well-measured galaxies (nuisance < 0.09 dex, N = {(G.s_nuis<0.09).sum()}) spread {G[G.s_nuis<0.09].dg.std():.3f}"
  f" vs rms nuisance {np.sqrt((G[G.s_nuis<0.09].s_nuis**2).mean()):.3f}; poorly measured spread {G[G.s_nuis>=0.09].dg.std():.3f}"
  f" vs {np.sqrt((G[G.s_nuis>=0.09].s_nuis**2).mean()):.3f}")
G.to_csv("RESULT_154_per_galaxy.csv", index=False, float_format="%.4f")
open("RESULT_154_numbers.txt", "w").write("\n".join(out)+"\n")
