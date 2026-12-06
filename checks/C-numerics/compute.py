"""Produce v_l tables and S_edge(b) for all smearing/cutoff choices (eps = 1).

S_edge(b) = 1/2 sum_l w_l (2l+1) log v_l,   v_l = b^-4 g_l(delta/b)
  hard cutoff  : w_l = 1 for 1 <= l <= L = floor(b/eps) = b (b integer), 0 otherwise
  smooth cutoff: w_l = exp(-(l eps/b)^2), all l >= 1 (truncated at l = 6.5 b, weight < e^-42)
Outputs data.npz.
"""
import numpy as np
from math import fsum
from vl import g_l

H_STEP = 0.01
out = {}

# ---- case K: delta = kappa*b (g_l independent of b) --------------------------------
for kappa in [0.1, 0.05, 0.03]:
    LMAX = 13000
    g = g_l(LMAX, kappa, h=H_STEP)
    ls = np.arange(1, LMAX + 1)
    out['gK_%g' % kappa] = g
    # hard cutoff for every integer L = b from 5 to LMAX
    terms = 0.5 * (2 * ls + 1) * np.log(g)
    cum = np.cumsum(terms)            # sum_{l<=L}
    Lh = np.arange(5, LMAX + 1)
    S_hard = cum[Lh - 1] - 2.0 * (Lh ** 2 + 2 * Lh) * np.log(Lh)
    out['K%g_hard_b' % kappa] = Lh
    out['K%g_hard_S' % kappa] = S_hard
    # smooth cutoff for b up to LMAX/6.5
    bs = np.unique(np.round(np.geomspace(10, LMAX / 6.5, 120)).astype(int))
    Ss = []
    for b in bs:
        w = np.exp(-(ls / b) ** 2)
        Ss.append(fsum(0.5 * w * (2 * ls + 1) * (np.log(g) - 4 * np.log(b))))
    out['K%g_smooth_b' % kappa] = bs
    out['K%g_smooth_S' % kappa] = np.array(Ss)
    print('kappa', kappa, 'done', flush=True)

# ---- case E: delta = eps = 1 (g_l depends on b through dp = 1/b) ----------------------
bs = np.unique(np.round(np.geomspace(10, 2000, 90)).astype(int))
SH, SS, g_store = [], [], {}
for b in bs:
    lmax = int(6.5 * b) + 10
    g = g_l(lmax, 1.0 / b, h=H_STEP)
    ls = np.arange(1, lmax + 1)
    logv = np.log(g) - 4 * np.log(b)
    SH.append(fsum(0.5 * (2 * ls[:b] + 1) * logv[:b]))
    w = np.exp(-(ls / b) ** 2)
    SS.append(fsum(0.5 * w * (2 * ls + 1) * logv))
    if b in (20, 50, 100, 200, 500, 1000, 2000) or b == bs[-1]:
        g_store[int(b)] = g
    print('b', b, flush=True)
out['E_b'] = bs
out['E_hard_S'] = np.array(SH)
out['E_smooth_S'] = np.array(SS)
for b, g in g_store.items():
    out['gE_%d' % b] = g
np.savez('data.npz', **out)
print('saved')
