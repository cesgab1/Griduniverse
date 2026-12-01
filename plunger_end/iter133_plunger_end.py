"""PREREG 133: alpha dipole status (T1) and alignment of direction-dependent signals (T2)."""
import numpy as np
from scipy.integrate import quad
from skydir import radec_to_vec, gal_to_vec, sep_deg, chance_axis
out=[]; P=lambda s="": (print(s), out.append(s))
pole = radec_to_vec(17.3*15, -61.0)                        # King+2012
A = 9.7; Bdist = 1.1                                       # ppm ; ppm per Gly (distance form)
def lookback_gyr(z, H0=70, Om=0.3):
    tH = 977.8/H0
    return tH*quad(lambda x: 1/((1+x)*np.sqrt(Om*(1+x)**3+1-Om)), 0, z)[0]
P("T1  dipole prediction vs newer measurements (ppm; m = 0 assumed, King+2012 monopole not retrieved)")
sights = [("HE 0515-4414 ESPRESSO (Murphy+2022)", 79.28, -44.18, 1.15, 1.3, np.hypot(1.3,0.4), None),
          ("HE 0515-4414 HARPS+comb (Milakovic+2021)", 79.28, -44.18, 1.15, -0.27, 2.41, None),
          ("PKS 1830-211 ALMA (Muller+2025)", 278.42, -21.06, 0.886, 0.0, None, 0.55),
          ("B 0218+357 ALMA (Muller+2025)", 35.27, 35.94, 0.685, 0.0, None, 1.5)]
for lab, ra, dec, z, val, err, lim3 in sights:
    cosT = np.dot(radec_to_vec(ra, dec), pole)
    pA = A*cosT; pB = Bdist*cosT*lookback_gyr(z)
    if err:
        P(f"   {lab:42s} cos={cosT:+.2f}: predicted {pA:+.1f} (angular) / {pB:+.1f} (distance); measured {val:+.1f} +/- {err:.1f}"
          f" -> off by {(val-pA)/err:+.1f} / {(val-pB)/err:+.1f} sigma")
    else:
        P(f"   {lab:42s} cos={cosT:+.2f}: predicted {pA:+.1f} / {pB:+.1f}; measured |d| < {lim3} (3 sigma)"
          f" -> {'EXCLUDES' if abs(pA)>lim3 else 'allows'} angular, {'EXCLUDES' if abs(pB)>lim3 else 'allows'} distance form")
P("   (coordinates of PKS 1830-211 and B 0218+357 from memory; standard catalogue values)")

P("\nT2  axes (sign ignored); chance two random axes lie within theta = 1 - cos(theta)")
dirs = {"S1 alpha dipole (King+2012)": pole,
        "S2 quasar matter dipole (Secrest+2021)": gal_to_vec(238.2, 28.8),
        "S2' radio matter dipole (Secrest+2022)": gal_to_vec(196, 46),
        "S3 CMB hemispherical asymmetry (Planck 2018)": gal_to_vec(221, -20),
        "ref CMB kinematic dipole (our motion)": gal_to_vec(264.02, 48.25)}
names = list(dirs)
for i in range(len(names)):
    for j in range(i+1, len(names)):
        th = sep_deg(dirs[names[i]], dirs[names[j]])
        P(f"   {names[i][:30]:30s} vs {names[j][:30]:30s}: {th:5.1f} deg  (chance {chance_axis(th):.2f})")
th12 = sep_deg(dirs[names[0]], dirs[names[1]]); th13 = sep_deg(dirs[names[0]], dirs[names[3]]); th23 = sep_deg(dirs[names[1]], dirs[names[3]])
p = chance_axis(th12)*chance_axis(th13)*chance_axis(th23)*3
P(f"   combined chance for S1-S2-S3 (product x3 look-elsewhere, rough): {min(p,1):.2f} -> "
  f"{'common end' if p<0.01 else 'NO common end'}")
open("RESULT_133_numbers.txt","w").write("\n".join(out)+"\n")
