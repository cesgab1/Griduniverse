"""PREREG 156: all/isolated lensing ratio in inner rings (neighbour mass mostly outside) vs outer rings."""
import numpy as np
conv = 4*6.674e-11*1.989e30/(3.086e16)**2; D = "../light_share/data/"
out=[]; P=lambda s="": (print(s), out.append(s))
def L(pref, b):
    d = np.loadtxt(f"{D}{pref}_Massbin-{b}.txt"); return d[:,0], d[:,1]/d[:,4]*conv, d[:,3]/d[:,4]*conv
def ratio(lo, hi, lab):
    res = []
    for b in range(1,5):
        xi, yi, ei = L("Fig-9_RAR-KiDS-isolated", b); xa, ya, ea = L("Fig-A4_RAR-KiDS-all", b)
        m = (xi >= lo) & (xi < hi) & (yi > 0) & (ya > 0) & np.isclose(xi, xa, rtol=0.05)
        if m.sum() == 0: P(f"  {lab} bin {b}: no points"); continue
        r = ya[m]/yi[m]; er = r*np.hypot(ea[m]/ya[m], ei[m]/yi[m]); w = 1/er**2
        R, e = np.sum(w*r)/w.sum(), 1/np.sqrt(w.sum()); res.append((R, e))
        P(f"  {lab} bin {b}: {m.sum()} pts, g_bar {xi[m].min():.1e}-{xi[m].max():.1e}: all/iso = {R:.3f} +/- {e:.3f}")
    R = np.array(res); w = 1/R[:,1]**2; Rm, eRm = np.sum(w*R[:,0])/w.sum(), 1/np.sqrt(w.sum())
    P(f"  {lab} COMBINED: {Rm:.3f} +/- {eRm:.3f} ({(Rm-1)/eRm:+.1f} sigma); 2-sigma range {Rm-2*eRm:.3f}-{Rm+2*eRm:.3f}")
    return Rm, eRm
P("INNER rings (g_bar 1e-13 .. 2e-12; neighbours mostly outside):"); Ri, ei = ratio(1e-13, 2e-12, "inner")
P("OUTER rings (g_bar < 1e-13; neighbours inside):");               Ro, eo = ratio(1e-16, 1e-13, "outer")
P(f"outer - inner = {Ro-Ri:+.3f} +/- {np.hypot(ei,eo):.3f} ({(Ro-Ri)/np.hypot(ei,eo):+.1f} sigma)")
open("RESULT_156_numbers.txt","w").write("\n".join(out)+"\n")
