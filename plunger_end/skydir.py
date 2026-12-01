"""Helpers: convert directions and compute axis separations (sign ignored)."""
import numpy as np
def radec_to_vec(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
# galactic -> equatorial (J2000) rotation
_R = np.array([[-0.0548755604, -0.8734370902, -0.4838350155],
               [ 0.4941094279, -0.4448296300,  0.7469822445],
               [-0.8676661490, -0.1980763734,  0.4559837762]])
def gal_to_vec(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    g = np.array([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)])
    return _R.T @ g
def sep_deg(u, v, axis=True):
    c = np.clip(np.dot(u, v), -1, 1)
    if axis: c = abs(c)
    return np.degrees(np.arccos(c))
def chance_axis(theta_deg):   # P(two random axes within theta)
    return 1 - np.cos(np.radians(theta_deg))
if __name__ == "__main__":
    # check: galactic centre (0,0) -> RA 266.4, Dec -28.9
    v = gal_to_vec(0, 0); ra = np.degrees(np.arctan2(v[1], v[0])) % 360; dec = np.degrees(np.arcsin(v[2]))
    print(f"galactic centre -> RA {ra:.1f}, Dec {dec:.1f} (expect 266.4, -28.9)")
