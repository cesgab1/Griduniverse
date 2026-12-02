"""EXPLORATORY (post-hoc, not pre-registered): is the offset-vs-environment correlation driven by galaxy properties?"""
import re, numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
KPC = 3.086e19; SH = "../shear_migration/data/"
rows = [[p[0]]+[float(x) for x in p[1:]] for p in (l.split() for l in open(SH+"MassModels_Lelli2016c.mrt"))
        if len(p) == 10 and p[1].replace('.','',1).isdigit()]
d = pd.DataFrame(rows, columns="gal D R V eV Vgas Vdisk Vbul SBd SBb".split())
d["gb"] = (d.Vgas*np.abs(d.Vgas)+0.5*d.Vdisk**2+0.7*d.Vbul**2)*1e6/(d.R*KPC)
props = d[d.gb > 0].groupby("gal").agg(D=("D","first"), lgb=("gb", lambda x: np.log10(x).mean()),
        Vmax=("V","max"), fgas=("Vgas", lambda x: 0)).reset_index()
last = d.sort_values("R").groupby("gal").last()
props["fgas"] = props.gal.map((last.Vgas**2/(last.Vgas**2+0.5*last.Vdisk**2+0.7*last.Vbul**2)).clip(0,1))
canon = lambda n: re.sub(r"(\D)0*(\d+)", r"\1\2", n.replace(" ", "").upper())
G = pd.read_csv("RESULT_154_per_galaxy.csv").merge(props, on="gal")
ch = pd.read_csv("../busy_neighbours/data/chae2021_parsed.csv"); ch["key"] = ch.gal.map(canon)
G["key"] = G.gal.map(canon); m = G.merge(ch.drop(columns="gal"), on="key")
out=[]; P=lambda s="": (print(s), out.append(s))
P(f"N = {len(m)}")
for c in ("D","lgb","Vmax","fgas"):
    P(f"  logeN_max vs {c:5s}: rho {spearmanr(m.logeN_max, m[c])[0]:+.2f};  offset vs {c:5s}: rho {spearmanr(m.dg, m[c])[0]:+.2f}")
def partial(x, y, Z):
    R = lambda v: rankdata(v)
    Zm = np.column_stack([np.ones(len(x))]+[R(z) for z in Z])
    rx = R(x)-Zm@np.linalg.lstsq(Zm, R(x), rcond=None)[0]; ry = R(y)-Zm@np.linalg.lstsq(Zm, R(y), rcond=None)[0]
    return spearmanr(rx, ry)
r, p = partial(m.dg, m.logeN_max, [m.D, m.lgb, m.Vmax, m.fgas])
P(f"partial rank correlation offset vs logeN_max | D, mean g_bar, Vmax, f_gas: rho = {r:+.3f}, p = {p:.3f}")
# block bootstrap
rng = np.random.default_rng(1); bs = [spearmanr(*m.sample(len(m), replace=True, random_state=rng)[["dg","logeN_max"]].values.T)[0] for _ in range(4000)]
P(f"bootstrap raw rho: {np.mean(bs):+.3f}, 95% [{np.percentile(bs,2.5):+.3f}, {np.percentile(bs,97.5):+.3f}]")
# slope: offset per dex of external field
b = np.polyfit(m.logeN_max, m.dg, 1)[0]; P(f"linear slope: {b:+.3f} dex offset per dex of external field")
open("RESULT_154_controls_numbers.txt","w").write("\n".join(out)+"\n")
