"""Compare the exact v_l with the 'factorized' guess
   v_l^fact = (l(l+1)/pi) int dk k^3 [j_l(kb)/(kb)]^2 |f~(k)|^2,  f~(k) = exp(-k^2 delta^2/2)  (b = 1)
which replaces F_l(k) = int dr f(r) j_l(kr)/(kr) by f~(k) j_l(kb)/(kb)."""
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import quad
from vl import g_l
def g_fact(l, dp):
    f = lambda k: l*(l+1)/np.pi * k**3 * (spherical_jn(l, k)/k)**2 * np.exp(-k*k*dp*dp)
    kmax = max(l, 1) + 40/dp
    pts = np.linspace(1e-12, kmax, 400)
    return sum(quad(f, pts[i], pts[i+1], limit=200, epsrel=1e-11)[0] for i in range(len(pts)-1))
for dp in [0.1, 0.01]:
    G = g_l(400, dp, h=0.01)
    for l in [1, 3, 10, 30, 100, 300]:
        gf = g_fact(l, dp)
        print('delta/b=%g l=%3d  exact %.6e  factorized %.6e  ratio %.4f' % (dp, l, G[l-1], gf, gf/G[l-1]))
