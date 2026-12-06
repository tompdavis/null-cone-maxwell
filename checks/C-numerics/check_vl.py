"""Accuracy checks of vl.py: normalization of H, mpmath reference values of g_l, convergence."""
import numpy as np, mpmath as mp
from vl import H_of_eta, g_l, g_l_leading, eta_max
from scipy.integrate import quad
mp.mp.dps = 25
for dp in [0.1, 0.01, 1/2000]:
    em = eta_max(dp)
    I = quad(lambda e: H_of_eta(e, dp)[0], 0, em, points=[dp, 3*dp], limit=400, epsabs=0, epsrel=1e-13)[0]
    print('dp=%g  2*int_0^inf H = %.14f (should be 1)' % (dp, 2*I))

def g_ref(l, dp):
    # (l(l+1)/pi) int_0^etamax H(eta) Q_l(cosh eta) d eta, Q_l via mpmath; log singularity at 0 handled by splitting
    em = eta_max(dp)
    Hm = lambda e: mp.mpf(H_of_eta(float(e), dp, nr=200)[0])
    def Q(e):
        if e < mp.mpf('1e-6'):   # small-eta expansion, error O(e^2 l^2 log e)
            return -mp.log(e/2) - mp.euler - mp.digamma(l+1)
        return mp.legenq(l, 0, mp.cosh(e), type=3).real
    f = lambda e: Hm(e)*Q(e)
    pts = [0] + [dp*k for k in (1e-4, 1e-2, 0.3, 1, 2, 4, 8)] + [em]
    pts = sorted(set(p for p in pts if p <= em))
    return l*(l+1)/mp.pi*mp.quad(f, pts)

for dp in [0.1, 0.01]:
    G = g_l(400, dp)
    for l in [1, 2, 10, 50]:
        ref = g_ref(l, dp)
        print('dp=%g l=%d  g_l=%.15e  mpmath=%.15e  rel.diff=%.2e  leading-approx=%.6e' %
              (dp, l, G[l-1], ref, G[l-1]/float(ref)-1, g_l_leading(l, dp)))

# convergence of the production quadrature
for dp in [0.1, 1/2000]:
    lmax = 13000
    G0 = g_l(lmax, dp)
    for kw in [dict(h=0.01), dict(nphi=400), dict(nr=200), dict(umin=np.log(1e-17))]:
        G1 = g_l(lmax, dp, **kw)
        print('dp=%g %s: max|dlog g| = %.2e' % (dp, kw, np.max(np.abs(np.log(G1/G0)))))
