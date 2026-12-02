"""PREREG 142: R = e_fit / e_N,env across tertiles of e_N,env; both clustering bounds; galaxy bootstrap."""
import numpy as np, pandas as pd
from scipy.stats import spearmanr
d = pd.read_csv("data/chae2021_parsed.csv")
rng = np.random.default_rng(142)
out=[]; P=lambda s="": (print(s), out.append(s))
P(f"{len(d)} galaxies with both a fitted external effect and a static environmental estimate")
P(f"fitted e~: median {d.e_fit.median():.3f}; {(d.e_fit <= 0).sum()} fits <= 0")
for bound in ("max", "no"):
    eN = 10**d[f"logeN_{bound}"]; R = d.e_fit/eN
    q = pd.qcut(d[f"logeN_{bound}"], 3, labels=["quiet", "middle", "busy"])
    meds = {k: np.median(R[q == k]) for k in ["quiet", "middle", "busy"]}
    diffs = []
    for _ in range(5000):
        i = rng.integers(0, len(d), len(d)); Ri, qi = R.values[i], q.values[i]
        diffs.append(np.median(Ri[qi == "busy"]) - np.median(Ri[qi == "quiet"]))
    dm, de = meds["busy"] - meds["quiet"], np.std(diffs)
    rho = spearmanr(d.e_fit, eN).correlation
    P(f"\n'{bound} clustering' bound: median R by tertile quiet/middle/busy = "
      f"{meds['quiet']:.2f} / {meds['middle']:.2f} / {meds['busy']:.2f}")
    P(f"   busy - quiet = {dm:+.2f} +/- {de:.2f} ({dm/de:+.1f} sigma); Spearman(e~, e_N,env) = {rho:+.2f}")
    P(f"   median e~ by tertile: " + " / ".join(f"{np.median(d.e_fit[q == k]):.3f}" for k in ["quiet", "middle", "busy"])
      + f";  median e_N,env: " + " / ".join(f"{np.median(eN[q == k]):.4f}" for k in ["quiet", "middle", "busy"]))
open("RESULT_142_numbers.txt","w").write("\n".join(out)+"\n")
