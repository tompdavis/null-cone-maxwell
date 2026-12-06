"""delta = eps: remainder D(b) = S - S_A - M on b = 10..2e4 (data.npz + data_big.npz).
Question: does D contain a log b term?  Theory (README): D = const + O(1/b) - (1/24) lnln b + O(1/ln b), no ln b."""
import numpy as np
from math import fsum
from scipy.special import k0e
d1 = np.load('data.npz'); d2 = np.load('data_big.npz')
b = np.concatenate([d1['E_b'], d2['E_b']]).astype(float)
def lsq(X, y):
    sc = np.abs(X).max(0); A = X/sc
    co, *_ = np.linalg.lstsq(A, y, rcond=None); return co/sc
def parts(bb, cut):
    bb = int(bb)
    l = np.arange(1, bb+1) if cut == 'hard' else np.arange(1, int(6.5*bb)+11)
    w = np.ones(len(l)) if cut == 'hard' else np.exp(-(l/bb)**2)
    s = l + 0.5
    return fsum(0.5*w*(2*l+1)*np.log(l*(l+1)/(4*np.pi*bb**4))), fsum(w*s*np.log(k0e(s*s/(2.0*bb*bb))))
L = np.log(b); LL = np.log(L)
res = {}
for cut in ['hard', 'smooth']:
    S = np.concatenate([d1['E_%s_S' % cut], d2['E_%s_S' % cut]])
    P = np.array([parts(x, cut) for x in b]); D = S - P[:, 0] - P[:, 1]
    print('\n=== %s cutoff ===' % cut)
    print('  b :', np.array2string(b[::10], precision=0))
    print('  D :', np.array2string(D[::10], precision=6))
    for lo in [20, 100, 500]:
        m = b >= lo
        for name, cols in [('1,1/b,lnb', [b**0, 1/b, L]),
                           ('1,1/b,1/b^2,lnb', [b**0, 1/b, b**-2., L]),
                           ('1,1/b,lnb,lnlnb', [b**0, 1/b, L, LL]),
                           ('1,1/b,lnb,lnlnb,1/lnb', [b**0, 1/b, L, LL, 1/L]),
                           ('1,1/b,lnb,1/lnb (lnln fixed -1/24)', [b**0, 1/b, L, 1/L])]:
            y = D[m] + (LL[m]/24 if 'fixed' in name else 0)
            X = np.stack([c[m] for c in cols], 1); co = lsq(X, y)
            rms = np.sqrt(np.mean((X@co - y)**2))
            print('  b>=%3d [%-36s] coef(ln b) = %+.5f  rms %.1e' % (lo, name, co[2], rms))
    # same tests with ln b omitted
    for lo in [20, 100]:
        m = b >= lo
        for name, cols in [('1,1/b,lnlnb,1/lnb', [b**0, 1/b, LL, 1/L]), ('1,1/b,1/lnb (lnln fixed -1/24)', [b**0, 1/b, 1/L])]:
            y = D[m] + (LL[m]/24 if 'fixed' in name else 0)
            X = np.stack([c[m] for c in cols], 1); co = lsq(X, y)
            print('  b>=%3d [%-36s] no ln b: rms %.1e  coefs %s' % (lo, name, np.sqrt(np.mean((X@co - y)**2)), np.array2string(co, precision=4)))
