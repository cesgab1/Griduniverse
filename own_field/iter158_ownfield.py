"""PREREG 158: offset (154) vs our own external field (Kourkchi & Tully 2017 groups)."""
import re, numpy as np, pandas as pd
from scipy.stats import spearmanr
out=[]; P=lambda s="": (print(s), out.append(s))
F = pd.read_csv("data/own_field.csv", comment="#")
G = pd.read_csv("../host_or_medium/RESULT_157_classified.csv")[["gal","dg","cls","s_nuis"]]
m = G.merge(F, on="gal"); P(f"N = {len(m)}")
canon = lambda n: re.sub(r"(\D)0*(\d+)", r"\1\2", n.replace(" ","").upper())
ch = pd.read_csv("../busy_neighbours/data/chae2021_parsed.csv"); ch["key"] = ch.gal.map(canon); m["key"] = m.gal.map(canon)
c = m.merge(ch[["key","logeN_max"]], on="key")
r, p = spearmanr(c.vec5, c.logeN_max); P(f"(1) sanity: our vec5 vs Chae logeN_max: rho {r:+.2f} (p {p:.1e}, N {len(c)})")
rng = np.random.default_rng(3)
P("(2) offset vs our field (N = 77):")
for col in ("vec5","scal5","max5","vec10"):
    r, p = spearmanr(m.dg, m[col])
    bs = [spearmanr(*m.sample(len(m), replace=True, random_state=rng)[["dg",col]].values.T)[0] for _ in range(2000)]
    P(f"    {col:6s}: rho {r:+.3f}, p {p:.3f}, bootstrap 95% [{np.percentile(bs,2.5):+.2f}, {np.percentile(bs,97.5):+.2f}]"
      + ("   <- PRIMARY" if col == "vec5" else ""))
X = np.column_stack([np.ones(len(m)), m.vec5, (m.cls=="satellite").astype(float)]); y = m.dg.values
beta = np.linalg.lstsq(X, y, rcond=None)[0]
bs = np.array([np.linalg.lstsq(X[i], y[i], rcond=None)[0] for i in (rng.integers(0,len(m),len(m)) for _ in range(5000))]); se = bs.std(0)
P(f"    regression: {beta[1]:+.3f} (+/-{se[1]:.3f}) x log e_N [{beta[1]/se[1]:+.1f} sigma]; satellite {beta[2]:+.3f} (+/-{se[2]:.3f}) [{beta[2]/se[2]:+.1f} sigma]")
# galaxies WITHOUT Chae estimates: is the trend there in new galaxies only?
n = m[~m.key.isin(ch.key)]
if len(n) > 5:
    r, p = spearmanr(n.dg, n.vec5); P(f"    galaxies NOT in Chae's sample (N {len(n)}): rho {r:+.3f}, p {p:.3f}")
open("RESULT_158_numbers.txt","w").write("\n".join(out)+"\n")
