"""Extend the delta = eps case to b up to 2e4 (both cutoffs), to give the remainder D(b) more lever arm."""
import numpy as np
from math import fsum
from vl import g_l
bs = np.unique(np.round(np.geomspace(2000, 20000, 9)).astype(int))[1:]
SH, SS = [], []
for b in bs:
    lmax = int(6.5*b) + 10
    g = g_l(lmax, 1.0/b, h=0.01, chunk=200)
    ls = np.arange(1, lmax+1); logv = np.log(g) - 4*np.log(b)
    SH.append(fsum(0.5*(2*ls[:b]+1)*logv[:b]))
    SS.append(fsum(0.5*np.exp(-(ls/b)**2)*(2*ls+1)*logv))
    print(b, flush=True)
np.savez('data_big.npz', E_b=bs, E_hard_S=np.array(SH), E_smooth_S=np.array(SS))
