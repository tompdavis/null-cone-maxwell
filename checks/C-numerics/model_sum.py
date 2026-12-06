"""Leading scaling model for delta = eps:  Phi_l = 4 pi g_l/(l(l+1)) ~ e^q K0(q), q = s^2 dp^2/2, s=l+1/2, dp = 1/L.
M(L) = sum_{l=1}^{L} s F(s/L),  F(y) = log(e^{y^2/2} K0(y^2/2)).
Euler-Maclaurin (midpoint form) predicts M = L^2 int_0^{1+h} yF - L^2 int_0^h yF + (1/24)[(yF)'(h) - (yF)'(1+h)] + ...
The small-y end has F ~ log(2 log(2/y) - gamma): it produces log log L and 1/log L terms but no pure log L.
We test this by computing M(L) to L = 1e7 and fitting the remainder."""
import numpy as np
from math import fsum
from scipy.special import k0e
from scipy.integrate import quad

F = lambda y: np.log(k0e(y*y/2))
from scipy.special import k1e
xg, wg = np.polynomial.legendre.leggauss(10)
def Fp(y):   # F'(y) = y (1 - K1/K0)
    q = y*y/2; return y*(1 - k1e(q)/k0e(q))
def Fpp(y):
    q = y*y/2; rho = k1e(q)/k0e(q)
    return (1 - rho) - y*y*(-1 - rho/q + rho*rho)
LSPLIT = 1000
def R_of_L(L):
    # R(L) = M(L) - L^2 int_0^{1+h} yF dy, computed cell by cell (no large cancellations).
    # cells l < LSPLIT: 10-point Gauss-Legendre per cell; l >= LSPLIT: midpoint-rule error -f''/24
    # (next term -f''''/1920 is < 1e-9 in total there).
    l = np.arange(1, min(L, LSPLIT-1)+1).astype(float)
    sig = l[:, None] + 0.5 + 0.5*xg[None, :]
    cell = 0.5*np.sum(wg[None, :]*sig*F(sig/L), axis=1)
    parts = [fsum((l+0.5)*F((l+0.5)/L) - cell)]
    for a in range(LSPLIT, L+1, 1_000_000):
        s = np.arange(a, min(a+1_000_000, L+1)) + 0.5
        y = s/L
        fpp = (2*Fp(y) + y*Fpp(y))/L
        parts.append(fsum(-fpp/24))
    pts = np.concatenate([[0], np.geomspace(1e-12, 1, 40)])
    head = fsum(quad(lambda x: x*F(x/L) if x > 0 else 0.0, pts[i], pts[i+1], epsabs=1e-16, epsrel=1e-13, limit=200)[0]
                for i in range(len(pts)-1))
    return fsum(parts) - head, head

Ls = np.unique(np.round(np.logspace(2, 7, 41)).astype(int))
R, T = [], []
for L in Ls:
    h = 1.0/L
    r, head = R_of_L(int(L))
    dF = Fp
    # T removes the explicit Euler-Maclaurin small-y boundary terms: -L^2 int_0^h yF (= -head) and (1/24)(yF)'(h)
    t = r + head - (1/24)*(F(h) + h*dF(h))
    R.append(r); T.append(t)
    print('L=%9d  R=%.10f  T=%.10f' % (L, r, t), flush=True)
R = np.array(R); T = np.array(T); lL = np.log(Ls.astype(float))
def fit(y, cols, m):
    X = np.stack([c[m] for c in cols], 1); co, *_ = np.linalg.lstsq(X, y[m], rcond=None)
    return co, np.sqrt(np.mean((X@co - y[m])**2))
for lo in [1e2, 1e3, 1e4]:
    m = Ls >= lo
    co, rms = fit(R, [lL**0, lL, np.log(lL), 1/lL, 1/lL**2], m)
    print('R fit, L>=%g: const %.4f  c(logL) %+.5f  c(loglogL) %+.4f  1/logL %+.4f 1/log^2 %+.4f rms %.1e' % (lo, *co, rms))
    co, rms = fit(T, [lL**0, lL, 1/lL, 1/lL**2], m)
    print('T fit, L>=%g: const %.4f  c(logL) %+.6f  1/logL %+.4f 1/log^2 %+.4f rms %.1e' % (lo, *co, rms))
np.savez('model_sum.npz', L=Ls, R=R, T=T)
