"""l-dependence of v_l at fixed b.
Tests: (a) is v_l = l(l+1) x const ?  (b) small-l law  v_l b^4 = (l(l+1)/2pi)[ln(b/delta) + ln2 - gamma/2 - psi(l+1)]
(derived from Q_l(cosh eta) ~ -ln(eta/2) - gamma - psi(l+1) averaged over the Gaussian H of variance 2 (delta/b)^2);
(c) uniform leading form v_l b^4 = l(l+1)/(4pi) e^q K0(q), q=(l+1/2)^2 delta^2/(2 b^2);
(d) local exponent alpha_eff(l) = d ln v_l / d ln(l(l+1))."""
import numpy as np
from scipy.special import digamma, k0e
from vl import g_l
d = np.load('data.npz')
def report(g, dp, label, lmax):
    l = np.arange(1, len(g)+1).astype(float)
    r = g/(l*(l+1))
    small = (l*(l+1)/(2*np.pi))*(np.log(1/dp) + np.log(2) - np.euler_gamma/2 - digamma(l+1))
    unif = l*(l+1)/(4*np.pi)*k0e((l+0.5)**2*dp*dp/2)
    a = np.gradient(np.log(g), np.log(l*(l+1)))
    print('\n%s  (delta/b = %g)' % (label, dp))
    print('  v_l/(l(l+1)) ratio  l=1 : l=%d = %.4f  (pure l(l+1) would give 1)' % (lmax, r[0]/r[lmax-1]))
    for ll in [1, 2, 5, 10, 30, 100, 300, 1000, 2000, 5000]:
        if ll <= len(g):
            print('  l=%5d  b^4 v_l/(l(l+1)) = %.6f   exact/small-l law = %.6f   exact/uniform = %.6f   alpha_eff = %.4f'
                  % (ll, r[ll-1], g[ll-1]/small[ll-1], g[ll-1]/unif[ll-1], a[ll-1]))
    # fit at l <= L/20 of  v_l b^4 = l(l+1)[A - B psi(l+1)]
    if dp > 0.01:
        print('  (small-l law needs delta/b << 1/l: not applicable here beyond l ~ 1)'); return
    m = l <= 0.1/dp
    X = np.stack([np.ones(m.sum()), -digamma(l[m]+1)], 1)
    co, *_ = np.linalg.lstsq(X, r[m], rcond=None)
    print('  fit l<=%d: v_l b^4/(l(l+1)) = A - B psi(l+1): A=%.5f B=%.5f (theory A=%.5f, B=1/2pi=%.5f), max rel res %.1e'
          % (m.sum(), co[0], co[1], (np.log(1/dp)+np.log(2)-np.euler_gamma/2)/(2*np.pi), 1/(2*np.pi), np.max(np.abs(X@co/r[m]-1))))
for b in [100, 1000, 2000]:
    report(g_l(int(6.5*b), 1/b, h=0.01), 1/b, 'delta = eps = 1, b = %d' % b, b)
report(d['gK_0.1'], 0.1, 'delta = 0.1 b', 2000)
report(d['gK_0.03'], 0.03, 'delta = 0.03 b', 2000)
