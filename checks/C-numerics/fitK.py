"""Case delta = kappa*b: large-l expansion of log g_l, analytic prediction of c, and direct fits of S_edge."""
import numpy as np
d = np.load('data.npz')

def lsq(X, y):
    # column-scaled least squares, returns coefficients and condition number
    sc = np.abs(X).max(0); A = X/sc
    coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    return coef/sc, np.linalg.cond(A)

for kappa in [0.1, 0.05, 0.03]:
    g = d['gK_%g' % kappa]; ls = np.arange(1, len(g)+1); s = ls + 0.5
    R = np.log(g) - np.log(ls*(ls+1)/s)
    print('\n=== kappa = %g ===' % kappa)
    # large-l expansion: R = C + D/s^2 + E/s^4 + F/s^6 ; also test for odd powers
    for lmin in [int(30/kappa), int(60/kappa)]:
        m = ls >= lmin
        X = np.stack([s[m]**0, s[m]**-2., s[m]**-4., s[m]**-6.], 1)
        co, _ = lsq(X, R[m]); res = np.max(np.abs(X@co - R[m]))
        X2 = np.stack([s[m]**0, s[m]**-1., s[m]**-2., s[m]**-3., s[m]**-4., s[m]**-6.], 1)
        co2, _ = lsq(X2, R[m])
        print('l>=%d: C=%.10f D=%.8f E=%.4g F=%.4g maxres=%.1e | with odd powers: coef(1/s)=%.2e coef(1/s^3)=%.2e D=%.6f'
              % (lmin, co[0], co[1], co[2], co[3], res, co2[1], co2[3], co2[2]))
    D = co[1]
    print('leading-order guess D ~ -1/(4 kappa^2) = %.6f' % (-1/(4*kappa**2)))
    print('PREDICTED c_hard = 5/24 + D = %.6f ; c_smooth = 29/24 + D = %.6f' % (5/24 + D, 29/24 + D))
    for cut in ['hard', 'smooth']:
        b = d['K%g_%s_b' % (kappa, cut)].astype(float); S = d['K%g_%s_S' % (kappa, cut)]
        for (lo, hi) in [(20, 2000), (50, 2000), (100, 2000), (200, 2000), (500, 2000), (200, 13000/(6.5 if cut=='smooth' else 1))]:
            m = (b >= lo) & (b <= hi)
            for nextra in [0, 1, 2, 3]:
                cols = [b**2*np.log(b), b**2, b*np.log(b), b, np.log(b), b**0] + [b**-k for k in range(1, nextra+1)]
                X = np.stack([c[m] for c in cols], 1)
                co, cond = lsq(X, S[m])
                rms = np.sqrt(np.mean((X@co - S[m])**2))
                print('  %-6s b in [%5d,%5d] +%d inverse powers: c = %+.5f   (b^2logb %.6f, blogb %.5f) rms %.1e' %
                      (cut, lo, hi, nextra, co[4], co[0], co[2], rms))
