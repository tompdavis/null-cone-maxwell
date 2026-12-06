"""Workstream H: zero-point focusing in a paper-like Gaussian state.

Linearized focusing along one generator y (paper eq. C.17b, 4.16), two polarizations:
    Xi = (1/4) * sum_alpha  int_eps^1 v (d_v z^alpha)^2 dv
Field at the point y:  z^alpha(v) = sum_{n=1}^N zeta_n cos(pi n (v-eps)/(1-eps)),
with zeta_n Gaussian, Var(zeta_n) = kappa * A_L / (2 s n),   A_L = (L+1)^2/(4 pi)
(sum_{l<=L,m} Y_lm(y)^2; same width for all l,m at fixed n, paper section 4.4).
kappa = O(1) normalization between the paper's canonical q_n and z (not fixed here; set to 1).

Then Xi = x^T M x summed over two polarizations, x unit Gaussians.
We compute: mean, relative width, and P(Xi <= X) by Monte Carlo and by a Chernoff bound.
"""
import numpy as np
rng = np.random.default_rng(0)
eps = 0.1

def matrix(N, g):               # g = kappa*A_L/(2 s): Var(zeta_n) = g/n
    v = np.linspace(eps, 1, 4001); w = np.gradient(v)
    n = np.arange(1, N+1)
    k = np.pi*n/(1-eps)
    S = -k[:, None]*np.sin(k[:, None]*(v[None, :]-eps))       # d_v of cos modes
    M = 0.25*(S*(v*w)[None, :]) @ S.T
    sd = np.sqrt(g/n)
    return M*sd[:, None]*sd[None, :]

def stats(N, g, X=1.0, nmc=200000):
    lam = np.linalg.eigvalsh(matrix(N, g)); lam = lam[lam > 0]
    mean = 2*lam.sum(); var = 2*2*(lam**2).sum()
    x = rng.standard_normal((nmc, lam.size, 2))
    xi = (lam[None, :, None]*x**2).sum(axis=(1, 2))
    p_mc = (xi <= X).mean()
    th = np.logspace(-3, 6, 400)                               # Chernoff: P <= e^{th X} prod (1+2 th lam)^-1
    logb = th*X - np.log1p(2*th[:, None]*lam[None, :]).sum(axis=1)
    return mean, np.sqrt(var)/mean, p_mc, min(0.0, logb.min())

print("g = kappa*(L+1)^2/(8 pi s);  mean Xi ~ c N^2 g")
print(f"{'N':>5} {'g':>9} {'N^2 g':>8} {'<Xi>':>9} {'rel.width':>9} {'P(Xi<=1) MC':>12} {'ln P bound':>11}")
for N, g in [(8, 1e-3), (16, 1e-3), (32, 1e-3), (64, 1e-3), (128, 1e-3), (256, 1e-3),
             (32, 1e-4), (100, 1e-4), (316, 1e-4), (64, 1e-2)]:
    m, rw, p, lb = stats(N, g)
    print(f"{N:5d} {g:9.1e} {N*N*g:8.2f} {m:9.3f} {rw:9.3f} {p:12.3e} {lb:11.2f}")
