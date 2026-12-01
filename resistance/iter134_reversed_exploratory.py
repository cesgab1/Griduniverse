"""EXPLORATORY (not pre-registered, added after seeing iter134): resistance REVERSED -- weak near the origin, strong far out:
k(r) = k0 (r/rs)^2 / (1 + (r/rs)^2). Purpose: understand which spatial pattern would mimic dark energy."""
import numpy as np, importlib.util
spec = importlib.util.spec_from_file_location("m", "iter134_resistance.py")
import sys; sys.argv = [sys.argv[0]]
src = open("iter134_resistance.py").read().split("out = []")[0]
src = src.replace("k = lambda rr: k0/(1+(rr/rs)**2) if k0 > 0 else 0*rr",
                  "k = lambda rr: k0*(rr/rs)**2/(1+(rr/rs)**2) if k0 > 0 else 0*rr")
ns = {}; exec(src, ns)
lc = min((ns['chi2_from_dL'](ns['dL_lcdm'](Om)), Om) for Om in np.linspace(0.05, 0.6, 111))
mil = ns['chi2_from_dL'](ns['dL_model'](0, 1))
best = (1e9,)
lines = [f"EXPLORATORY reversed resistance. LambdaCDM {lc[0]:.1f}; Milne {mil:.1f} (delta {mil-lc[0]:+.1f})"]
for k0 in [0.05, 0.1, 0.2, 0.3, 0.5, 1, 2]:
    row = []
    for rs in [0.1, 0.3, 1.0, 3.0]:
        dl = ns['dL_model'](k0, rs); c2 = ns['chi2_from_dL'](dl) if dl is not None else np.nan
        row.append(c2 - lc[0])
        if np.isfinite(c2) and c2 < best[0]: best = (c2, k0, rs)
    lines.append(f"  k0*T={k0:5.2f}: " + "  ".join(f"rs={rs}:{v:+7.1f}" for rs, v in zip([0.1,0.3,1,3], row)))
lines.append(f"best: delta vs LambdaCDM {best[0]-lc[0]:+.1f} at k0*T={best[1]}, rs={best[2]}")
print("\n".join(lines)); open("RESULT_134_reversed_exploratory.txt","w").write("\n".join(lines)+"\n")
