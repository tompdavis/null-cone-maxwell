"""Vacuum variance of the radially smeared radial electric field multipoles on a sphere.

Units: hbar = c = 1, Heaviside-Lorentz.  Sphere radius b, smearing f(r) = N(b, delta^2) in r
(normalized w.r.t. dr), mode  E_lm = int dr f(r) int dOmega Y_lm(rhat) E_r(r rhat).

Derived (see README / verify_formula.py):
   v_l = <E_lm^2> = (l(l+1)/pi) int_0^inf dk k^3 F_l(k)^2,   F_l(k) = int dr f(r) j_l(kr)/(kr)
       = (l(l+1)/(2pi)) int dr dr' f(r) f(r') Q_l(z)/(r^2 r'^2),  z = cosh ln(r/r')
       = (l(l+1)/pi)  int_0^inf d(eta) H(eta) Q_l(cosh eta)
       = (l(l+1)/pi)  int_0^inf dt e^{-(l+1/2) t} W(t),
   H(eta) = int d(rho) h(rho) h(rho+eta),  h(rho) = f(e^rho) e^{-rho}  (rho = ln r),
   W(t)   = int_0^t d(eta) H(eta) / sqrt(2cosh t - 2cosh eta).
v_l scales as v_l = b^{-4} g_l(delta/b); this module computes g_l(dp), dp = delta/b, with b = 1.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss


def H_of_eta(eta, dp, nr=120):
    """Autocorrelation H(eta) for b=1, Gaussian radial smearing of width dp (vectorized over eta)."""
    eta = np.atleast_1d(np.asarray(eta, float))
    e = np.exp(eta)
    A = 1.0 + e * e
    r0 = (1.0 + e) / A
    sig = dp / np.sqrt(A)
    # exponent of the r-independent Gaussian factor: (e-1)^2 / (2 dp^2 A)
    pref = np.exp(-eta) / (2 * np.pi * dp * dp) * np.exp(-np.expm1(eta) ** 2 / (2 * dp * dp * A))
    # int dr r^-3 exp(-(r-r0)^2/(2 sig^2)) by Gauss-Legendre on a window
    x, w = leggauss(nr)
    lo = np.maximum(r0 - 9.0 * sig, 0.1 * r0)
    hi = r0 + 12.0 * sig
    half = 0.5 * (hi - lo)[:, None]
    mid = 0.5 * (hi + lo)[:, None]
    r = mid + half * x[None, :]
    integ = np.sum(w[None, :] * half * r ** -3 * np.exp(-(r - r0[:, None]) ** 2 / (2 * sig[:, None] ** 2)), axis=1)
    return pref * integ


def eta_max(dp, expo=45.0):
    """eta beyond which H < e^-expo * H(0) (approximately)."""
    c = 2 * expo * dp * dp
    if c >= 1.0:
        return 8.0
    # (x-1)^2 = c (1+x^2)  ->  (1-c) x^2 - 2x + (1-c) = 0, larger root
    a = 1 - c
    x = (2 + np.sqrt(4 - 4 * a * a)) / (2 * a)
    return float(np.log(x))


def W_of_t(t, dp, nphi=200, nr=120):
    t = np.asarray(t, float)
    em = eta_max(dp)
    out = np.empty_like(t)
    xg, wg = leggauss(nphi)
    # branch 1: t <= em, eta = t sin(phi), phi in [0, pi/2]
    m1 = t <= em
    if m1.any():
        tt = t[m1][:, None]
        phi = (np.pi / 4) * (xg + 1)[None, :]
        wphi = (np.pi / 4) * wg[None, :]
        s = np.sin(phi)
        one_m_s = 2 * np.sin(np.pi / 4 - phi / 2) ** 2
        eta = tt * s
        a = tt * one_m_s / 2           # (t - eta)/2
        c = tt * (1 + s) / 2           # (t + eta)/2
        # t cos(phi) / sqrt(4 sinh a sinh c),  cos(phi) = sqrt(one_m_s (1+s))
        # = t sqrt(1+s) / sqrt(4 (sinh a / one_m_s) sinh c), sinh a/one_m_s = (t/2) sinhc(a)
        sinhc = np.where(a > 1e-8, np.sinh(a) / np.where(a > 0, a, 1), 1 + a * a / 6)
        kern = tt * np.sqrt(1 + s) / np.sqrt(4 * (tt / 2) * sinhc * np.sinh(c))
        Hv = H_of_eta(eta.ravel(), dp, nr).reshape(eta.shape)
        out[m1] = np.sum(wphi * Hv * kern, axis=1)
    m2 = ~m1
    if m2.any():
        tt = t[m2][:, None]
        eta = (em / 2) * (xg + 1)[None, :]
        weta = (em / 2) * wg[None, :]
        kern = 1 / np.sqrt(4 * np.sinh((tt - eta) / 2) * np.sinh((tt + eta) / 2))
        Hv = H_of_eta(eta.ravel()[:nphi], dp, nr)[None, :]
        out[m2] = np.sum(weta * Hv * kern, axis=1)
    return out


def g_l(lmax, dp, h=0.02, umin=np.log(1e-14), umax=np.log(60.0), nphi=200, nr=120, chunk=500):
    """g_l = b^4 v_l for l = 1..lmax (array index l-1)."""
    u = np.arange(umin, umax + h, h)
    t = np.exp(u)
    Wt = W_of_t(t, dp, nphi, nr)
    w = Wt * t * h
    w[0] *= 0.5
    w[-1] *= 0.5
    ls = np.arange(1, lmax + 1)
    lap = np.empty(lmax)
    for i0 in range(0, lmax, chunk):
        s = ls[i0:i0 + chunk] + 0.5
        lap[i0:i0 + chunk] = np.exp(-np.outer(s, t)) @ w
    lap += Wt[0] * t[0]  # [0, t_min] piece (W ~ const there)
    return ls * (ls + 1) / np.pi * lap


def g_l_leading(l, dp):
    """Leading small-dp approximation: g_l ~ l(l+1)/(4pi) e^q K0(q), q = (l+1/2)^2 dp^2 / 2."""
    from scipy.special import k0e
    q = (np.asarray(l) + 0.5) ** 2 * dp * dp / 2
    return l * (l + 1) / (4 * np.pi) * k0e(q)
