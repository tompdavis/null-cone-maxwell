"""Case delta = eps = 1: fits of S_edge(b), with and without log log b, after subtracting the exactly-known
piece S_A = 1/2 sum w_l (2l+1) log( l(l+1)/(4 pi b^4) )."""
import numpy as np
from math import fsum
d = np.load('data.npz')
b = d['E_b'].astype(float)

def lsq(X, y):
    sc = np.abs(X).max(0); A = X/sc
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef/sc

def S_A(bb, cut):
    bb = int(bb)
    if cut == 'hard':
        l = np.arange(1, bb+1); w = np.ones_like(l, float)
    else:
        l = np.arange(1, int(6.5*bb)+11); w = np.exp(-(l/bb)**2)
    return fsum(0.5*w*(2*l+1)*np.log(l*(l+1)/(4*np.pi*bb**4)))

L = np.log(b); LL = np.log(L)
bases = {
 'P':      lambda: [b**2*L, b**2, b*L, b, L, b**0],
 'P+1/b':  lambda: [b**2*L, b**2, b*L, b, L, b**0, 1/b],
 'P+lnln': lambda: [b**2*L, b**2, b*L, b, L, LL, b**0],
 'P+lnln+1/lnb': lambda: [b**2*L, b**2, b*L, b, L, LL, b**0, 1/L],
 'P+lnln+1/lnb+b/lnb': lambda: [b**2*L, b**2, b*L, b, b/L, L, LL, b**0, 1/L],
}
for cut in ['hard', 'smooth']:
    S = d['E_%s_S' % cut]
    SA = np.array([S_A(x, cut) for x in b]); SB = S - SA
    print('\n=== delta = eps, %s cutoff;  S_A has c_A = %s exactly ===' % (cut, '2/3' if cut=='hard' else '4/3'))
    for name, f in bases.items():
        for lo in [20, 50, 100, 200]:
            m = b >= lo
            X = np.stack([c[m] for c in f()], 1)
            co = lsq(X, S[m]); rms = np.sqrt(np.mean((X@co - S[m])**2))
            coB = lsq(X, SB[m])
            names = name.split('+')
            iL = 4 if 'b/lnb' not in name else 5
            extra = ''
            if 'lnln' in name: extra = ' coef(lnln b)=%+.4f' % co[iL+1]
            print('  %-22s b>=%4d : c(total fit) = %+9.4f | c_B(fit of S-S_A)+c_A = %+9.4f  rms %.1e%s' %
                  (name, lo, co[iL], coB[iL] + (2/3 if cut=='hard' else 4/3), rms, extra))
