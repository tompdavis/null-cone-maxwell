"""Smooth-cutoff version of model_sum.py: M_w(L) = sum_{l>=1} w_l s F(s/L), w_l = exp(-(l/L)^2), s = l+1/2.
The piece L^2 int_0^inf yF(y) e^{-(y-h/2)^2} dy is a regular power series in h = 1/L (no logs), so the log L / lnln L
content of M_w sits in R_w(L) = sum_l [f(l+1/2) - int_cell f] - int_0^1 f, f(sig) = sig F(sig/L) exp(-(sig-1/2)^2/L^2)."""
import numpy as np
from math import fsum
from scipy.special import k0e, k1e
from scipy.integrate import quad
F = lambda y: np.log(k0e(y*y/2))
def Fp(y):
    q = y*y/2; return y*(1 - k1e(q)/k0e(q))
def Fpp(y):
    q = y*y/2; rho = k1e(q)/k0e(q); return (1 - rho) - y*y*(-1 - rho/q + rho*rho)
xg, wg = np.polynomial.legendre.leggauss(10)
def f(sig, L):
    return sig*F(sig/L)*np.exp(-(sig-0.5)**2/L**2)
def fpp(sig, L):
    y = sig/L; w = np.exp(-(sig-0.5)**2/L**2)
    w1 = -2*(sig-0.5)/L**2*w; w2 = (-2/L**2 + 4*(sig-0.5)**2/L**4)*w
    Fv, F1, F2 = F(y), Fp(y)/L, Fpp(y)/L**2
    return sig*(F2*w + 2*F1*w1 + Fv*w2) + 2*(F1*w + Fv*w1)
def R_w(L, LSPLIT=1000):
    lmax = int(7*L) + 10
    l = np.arange(1, LSPLIT).astype(float)
    sig = l[:, None] + 0.5 + 0.5*xg[None, :]
    parts = [fsum(f(l+0.5, L) - 0.5*np.sum(wg[None, :]*f(sig, L), axis=1))]
    for a in range(LSPLIT, lmax+1, 1_000_000):
        s = np.arange(a, min(a+1_000_000, lmax+1)) + 0.5
        parts.append(fsum(-fpp(s, L)/24))
    pts = np.concatenate([[0], np.geomspace(1e-12, 1, 40)])
    head = fsum(quad(lambda x: f(x, L) if x > 0 else 0.0, pts[i], pts[i+1], epsabs=1e-16, epsrel=1e-13, limit=200)[0]
                for i in range(len(pts)-1))
    return fsum(parts) - head
Ls = np.unique(np.round(np.logspace(2, 6.5, 31)).astype(int))
R = np.array([R_w(int(L)) for L in Ls]); lL = np.log(Ls.astype(float))
for L_, r in zip(Ls[::5], R[::5]): print('L=%8d R_w=%.10f' % (L_, r))
for lo in [1e2, 1e3]:
    m = Ls >= lo
    X = np.stack([lL**0, lL, np.log(lL), 1/lL, 1/lL**2, 1/Ls], 1)[m]
    co, *_ = np.linalg.lstsq(X, R[m], rcond=None)
    print('R_w fit L>=%g: const %.4f c(lnL) %+.6f c(lnlnL) %+.4f  1/lnL %+.3f 1/ln^2 %+.3f 1/L %+.3f rms %.1e'
          % (lo, *co, np.sqrt(np.mean((X@co - R[m])**2))))
