# Workstream H: zero-point focusing in a paper-like Gaussian state

Question: do zero-point fluctuations count against the paper's clock budget (R2), or only real excitations (R1)?

## What the paper says (quoted from arXiv:2611.34924 v2)
- The clock is u_* = a^{-1/2} [ int_S int dv rho_S e^{Xi_y(v)} rho_S ] a^{-1/2} (5.4), with Xi the Weyl-ordered sum of squares (4.16).
  Its expectation in the incoming state is a Wigner average of the full classical clock (5.14). Zero-point shear is included.
- "<Omega_A| u_* |Omega_A> can diverge" (section 5.2).
- The existence argument for the diamond state is made "at fixed angular and radial resolution" (5.13, C.17d):
  it needs L_mult >= b exp[2 max Xi] (C.17d) together with L_mult <~ 4 l(D) (5.22).
- Its own two-field contraction gives <d^(2)> = (k_y/s) F sum_{n<=N} n, k_y ∝ B_L^2 (C.27), i.e. growth like N^2/s.
- Footnote 18: the probability of Xi_y(1) <= X is suggested to decrease with N; "If it tends to zero ... the derivative in (4.33) converges."

So by the paper's own equations the answer is R2: zero-point shear enters the clock.

## Calculation (own; `zero_point_focusing.py`, output in `.out`)
Linearized Xi = (1/4) sum_alpha int v (d_v z^alpha)^2 dv along one generator, modes cos(pi n (v-eps)/(1-eps)),
Var = kappa (L+1)^2 / (8 pi s n) per radial mode at a point (same width for all l, m), eps = 0.1, kappa = O(1) unknown.

| N^2 g | <Xi> | relative width | P(Xi <= 1) |
|---|---|---|---|
| 0.26 | 0.21 | 0.31 | 1.00 |
| 1.0 | 0.80 | 0.22 | 0.87 |
| 4.1 | 3.1 | 0.16 | < e^-21 |
| 16 | 12.4 | 0.11 | < e^-166 |
| 66 | 50 | 0.08 | < e^-648 |

with g = kappa (L+1)^2 / (8 pi s).

- <Xi> = 0.76 N^2 g = 0.030 kappa N^2 L^2 / s.
- Xi is sharply peaked (relative width ~ N^{-1/2}), so the transition is abrupt: the probability of an O(1)
  focusing goes from ~1 to exponentially small as N^2 L^2 passes ~ 30 s / kappa.
- Isotropic resolution N = L: N_* ~ 2.4 (s/kappa)^{1/4}, lambda_* = b/N_* ~ 0.3 sqrt(l_P b) (kappa = 1).
  Solar mass (b = 3 km): lambda_* ~ 7e-17 m.
- A photon's zero-point T_vv adds a term of the same order (derivations section 5.2), lowering N_* by about 2^{1/4}.

## Reading
Beyond lambda_* the vacuum-like Gaussian has exponentially small overlap with the diamond (clock reading
<= l(D) requires Xi = O(log(l(D)/b))). States in the diamond must have shear fluctuations below vacuum level
at shorter wavelengths. The paper's one-loop log (its section 5.5) treats modes down to l_P as free.
Whether the two are compatible is not shown in the paper and not settled here.
