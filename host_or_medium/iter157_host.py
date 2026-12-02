"""PREREG 157: offsets (iteration 154) by group role (Kourkchi & Tully 2017); regression with Chae logeN."""
import re, numpy as np, pandas as pd
out=[]; P=lambda s="": (print(s), out.append(s))
G = pd.read_csv("../patchy_medium/RESULT_154_per_galaxy.csv")
K = pd.read_csv("data/sparc_groups_KT17.csv", comment="#")
m = G.merge(K, on="gal")
gap = m.maxother - m.logK
m["cls"] = np.where(m.Nmem == 1, "alone", np.where(gap >= np.log10(3), "satellite", "dominant"))
rng = np.random.default_rng(2)
def boot(x, n=5000): return np.std([rng.choice(x, len(x)).mean() for _ in range(n)])
P(f"matched {len(m)} galaxies")
means = {}
for c in ("alone", "dominant", "satellite"):
    x = m[m.cls == c].dg.values; means[c] = (x.mean(), boot(x), len(x))
    P(f"  {c:10s}: N {len(x):2d}, mean offset {x.mean():+.3f} +/- {boot(x):.3f} dex")
for a, b in (("satellite","alone"), ("dominant","alone"), ("satellite","dominant")):
    d = means[a][0]-means[b][0]; e = np.hypot(means[a][1], means[b][1]); P(f"  {a} - {b}: {d:+.3f} +/- {e:.3f} ({d/e:+.1f} sigma)")
# dominant members in busy groups (>= 5 members) vs alone -- dimming predicts low, stripping predicts ~0
x = m[(m.cls=="dominant") & (m.Nmem >= 5)].dg.values
P(f"  dominant in groups >= 5: N {len(x)}, mean {x.mean():+.3f} +/- {boot(x):.3f}; minus alone {x.mean()-means['alone'][0]:+.3f}"
  f" +/- {np.hypot(boot(x), means['alone'][1]):.3f}")
# regression with Chae external field
canon = lambda n: re.sub(r"(\D)0*(\d+)", r"\1\2", n.replace(" ","").upper())
ch = pd.read_csv("../busy_neighbours/data/chae2021_parsed.csv"); ch["key"] = ch.gal.map(canon); m["key"] = m.gal.map(canon)
r = m.merge(ch[["key","logeN_max"]], on="key")
X = np.column_stack([np.ones(len(r)), r.logeN_max, (r.cls=="satellite").astype(float)]); y = r.dg.values
beta = np.linalg.lstsq(X, y, rcond=None)[0]
bs = []
for _ in range(5000):
    i = rng.integers(0, len(r), len(r)); bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
bs = np.array(bs); se = bs.std(0)
P(f"regression on N = {len(r)} (with Chae logeN): offset = {beta[0]:+.3f} {beta[1]:+.3f}(+/-{se[1]:.3f})*logeN {beta[2]:+.3f}(+/-{se[2]:.3f})*[satellite]")
P(f"  external-field term {beta[1]/se[1]:+.1f} sigma; satellite term {beta[2]/se[2]:+.1f} sigma")
P(f"  satellites in regression sample: {(r.cls=='satellite').sum()}; corr(logeN, satellite flag) = {np.corrcoef(r.logeN_max, r.cls=='satellite')[0,1]:+.2f}")
m.to_csv("RESULT_157_classified.csv", index=False, float_format="%.4f")
open("RESULT_157_numbers.txt","w").write("\n".join(out)+"\n")
