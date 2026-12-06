"""delta = eps case, decomposition S = S_A + M + D:
  S_A = 1/2 sum w (2l+1) log(l(l+1)/(4 pi b^4))      (exact power/log structure; c_A from Euler-Maclaurin / Mellin)
  M   = sum w (l+1/2) log(e^q K0(q)), q=(l+1/2)^2/(2 b^2)   (leading scaling model; no log b, see model_sum.py)
  D   = remainder (exact - model).
Checks: (i) c_A by fitting S_A (stable, pure power-law basis); (ii) does D contain log b?"""
import numpy as np
from math import fsum
from scipy.special import k0e
d = np.load('data.npz')
b = d['E_b'].astype(float)
def lsq(X, y):
    sc = np.abs(X).max(0); A = X/sc
    co, *_ = np.linalg.lstsq(A, y, rcond=None); return co/sc
def parts(bb, cut):
    bb = int(bb)
    l = np.arange(1, bb+1) if cut == 'hard' else np.arange(1, int(6.5*bb)+11)
    w = np.ones(len(l)) if cut == 'hard' else np.exp(-(l/bb)**2)
    s = l + 0.5
    SA = fsum(0.5*w*(2*l+1)*np.log(l*(l+1)/(4*np.pi*bb**4)))
    M = fsum(w*s*np.log(k0e(s*s/(2.0*bb*bb))))
    return SA, M
L = np.log(b); LL = np.log(L)
for cut in ['hard', 'smooth']:
    S = d['E_%s_S' % cut]
    P = np.array([parts(x, cut) for x in b]); SA, M = P[:, 0], P[:, 1]
    D = S - SA - M
    print('\n=== %s cutoff ===' % cut)
    # (i) c_A : S_A on a much longer range to show stability
    bl = np.unique(np.round(np.geomspace(20, 20000, 80))).astype(float)
    SAl = np.array([parts(x, cut)[0] for x in bl]); lbl = np.log(bl)
    for k in [1, 2, 3]:
        X = np.stack([bl**2*lbl, bl**2, bl*lbl, bl, lbl, bl**0] + [bl**-j for j in range(1, k+1)], 1)
        print('  S_A fit (+%d inverse powers, b=20..2e4): c_A = %.6f' % (k, lsq(X, SAl)[4]))
    print('  D(b) at b=%d..%d: ' % (b[0], b[-1]), np.array2string(D[::12], precision=6))
    for lo in [20, 50, 100, 200]:
        m = b >= lo
        for name, cols in [('b,1,lnb', [b, b**0, L]),
                           ('b,1,lnb,1/b', [b, b**0, L, 1/b]),
                           ('b,1,lnb,lnlnb,1/lnb', [b, b**0, L, LL, 1/L]),
                           ('b^2,b,1,lnb,lnlnb,1/lnb,1/b', [b**2, b, b**0, L, LL, 1/L, 1/b])]:
            X = np.stack([c[m] for c in cols], 1); co = lsq(X, D[m])
            rms = np.sqrt(np.mean((X@co - D[m])**2))
            print('  D fit b>=%3d [%-28s]: coef(ln b) = %+.5f   rms %.1e   all=%s' % (lo, name, co[cols.index(L) if False else [i for i,c in enumerate(cols) if c is L][0]], rms, np.array2string(co, precision=4)))
