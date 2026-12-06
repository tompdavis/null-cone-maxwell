# Workstream C: vacuum variances of the radial E-field multipoles on a sphere, and the log b coefficient of S_edge

Units: hbar = c = 1, Heaviside-Lorentz. Free Maxwell field in the Minkowski vacuum at t = 0. eps = 1.
Everything below is my own derivation and numerics. No source is quoted. Each number comes from a script in this folder, and the outputs are the `*.out` files.

## 1. Setup and derived formula (own derivation, checked numerically)

The observable is E_lm = ∫ dr f(r) ∫ dΩ Y_lm(r̂) E_r(r r̂). The smearing f is a Gaussian of width δ centred at r = b, normalized so that ∫ f dr = 1. Y_lm are real spherical harmonics.

**Mode content.** Expand A in transverse spherical waves, normalized so that ∫ d³x Φ*Φ' = δ(k-k')δ_ll'δ_mm'.
- TE (magnetic) waves: E ∝ j_l(kr) L Y_lm, and r̂·L = 0, so **E_r ≡ 0**.
- TM (electric) waves: E = sqrt(2/π) k (i/k) ∇×(j_l(kr) X_lm), with X_lm = L Y_lm / sqrt(l(l+1)). Using r·∇×(g L Y) = -i l(l+1) g Y gives
  E_r = sqrt(2/π) k sqrt(l(l+1)) [j_l(kr)/(kr)] Y_lm.
- l = 0 has no transverse mode, so **v_0 = 0**. This is also required by Gauss's law (no charge, so ∮E_r = 0).

**Vacuum variance.** The vacuum gives <E E> = Σ ∫dk (k/2) Φ Φ*. Hence

    v_l = <E_lm^2> = (l(l+1)/π) ∫_0^∞ dk k^3 F_l(k)^2,      F_l(k) = ∫ dr f(r) j_l(kr)/(kr).      (1)

This is independent of m. The prefactor is exactly l(l+1)/π.

Equivalent position-space form, using ∫ J_ν(ka)J_ν(kb')dk = Q_{ν-1/2}((a²+b'²)/(2ab'))/(π sqrt(ab')):

    <E_r(x)E_r(y)> = Σ_l (2l+1)/(4π) P_l(cos θ) C_l(r,r'),   C_l = l(l+1) Q_l(z)/(2π r² r'²),  z = cosh ln(r/r')
    v_l = (l(l+1)/π) ∫_0^∞ dη H(η) Q_l(cosh η),   H(η) = ∫dρ h(ρ)h(ρ+η),  h(ρ) = f(e^ρ) e^{-ρ}.            (2)

Scaling gives v_l = b^{-4} g_l(δ/b). For the numerics I use Heine's integral Q_l(cosh η) = ∫_η^∞ e^{-(l+½)t}(2cosh t - 2cosh η)^{-1/2} dt, so v_l becomes a Laplace transform in s = l+½.

Checks (`verify_formula.py`, output in `verify_formula.out`):
- The position-space correlator (2n n - 1)/(π² r⁴) matches the k-space form.
- C_l from angular projection of the correlator, from the TM k-integral (3), and from the Q_l formula agree to 15 digits.
- Heine's integral agrees with mpmath `legenq` to 15 digits.

**A sharp shell (δ → 0) is ill-defined.** Q_l has a log singularity at r = r', so v_l diverges like (l(l+1)/(2π b⁴)) ln(b/δ). Radial smearing is required.

**The "expected structure" in the task is only partly right.** v_l ∝ l(l+1), TM-only, and v_0 = 0 are all confirmed. The factorized form ∫dk k³ [j_l(kb)/(kb)]² |f̃(k)|², however, is **wrong for l ≳ b/δ**. It attaches the radial filter to |k| rather than to k_r. It gives exponentially small v_l there, while the exact v_l falls off only as a power law (`check_factorized.py`):

| δ/b | l = 10 | l = 30 | l = 100 | l = 300 |
|---|---|---|---|---|
| 0.1 | 0.32 | 1e-4 | 6e-37 | ~0 |
| 0.01 | 0.989 | 0.91 | 0.36 | 1e-4 |

(The table gives the ratio factorized/exact.)

## 2. Closed forms for the l-dependence (own derivation, confirmed numerically in `lfit.py`)

- **Small l (l ≪ b/δ):**
  b⁴ v_l = (l(l+1)/(2π)) [ ln(b/δ) + ln 2 - γ/2 - ψ(l+1) ] (1 + O(l²δ²/b²)).
  A free fit at b = 1000 and 2000 gives slope B = 0.1585-0.1589. The theory value is 1/2π = 0.15915.
- **Uniform leading form (δ ≪ b, all l):**
  b⁴ v_l = (l(l+1)/(4π)) e^q K_0(q), with q = (l+½)²δ²/(2b²).
  This holds to 3e-3 at l = 1 and to < 1e-5 for l ≳ 30 when δ = eps, b = 1000.
- **Large l (l ≫ b/δ):**
  v_l → l(l+1)/((l+½) 4 sqrt(π) b³ δ) × (1 - b²/(4δ²(l+½)²) + ...).

So **v_l is not l(l+1) × an l-independent factor.** It is l(l+1) × [ln(b/(lδ)) + const] for l ≪ b/δ, with the exact ψ(l+1) form above. It crosses over to v_l ∝ l for l ≫ b/δ.

The local exponent α_eff = d ln v_l / d ln(l(l+1)):
- δ = eps, b = 2000: 0.94 at l = 1, 0.85 at l = 100, 0.60 at l = L = 2000, tending to 0.5 beyond.
- δ = 0.1 b: 0.79 at l = 1, then 0.5 for l ≳ 100.

The l = 1 : l = L ratio of v_l/(l(l+1)) is 9.95 (δ = eps, b = 2000) and 530 (δ = 0.1b, l = 2000). A pure l(l+1) law would give 1.

## 3. Numerics (`vl.py`, `check_vl.py`)

g_l = b⁴ v_l is computed as (l(l+1)/π) ∫_0^∞ e^{-(l+½)t} W(t) dt:
- W(t) = ∫_0^t H(η)(2cosh t - 2cosh η)^{-1/2} dη, computed by Gauss-Legendre after η = t sin φ, which removes the endpoint singularity.
- H(η) is semi-analytic, because the Gaussian product is Gaussian in r.
- The Laplace integral is a trapezoid rule in ln t from 1e-14 to 60.

Accuracy:
- Against independent mpmath quadrature of (2) with mpmath `legenq`: relative error ≤ 2e-13.
- Changing the step, nodes, cutoffs or radial nodes changes ln g_l by ≤ 4e-13 for all l ≤ 13000, at both δ/b = 0.1 and δ/b = 1/2000.
- Errors that vary smoothly in l only feed the b² and b terms of S.

Runs:
- S_edge was computed for integer b, so that L = floor(b/eps) = b exactly with no floor jitter.
- δ = κb: κ = 0.1, 0.05, 0.03 (`compute.py`). g_l does not depend on b, so the hard cutoff is evaluated at every integer b up to 13000.
- δ = eps: 90 values of b from 10 to 2000 (`compute.py`), plus 8 values up to 2×10⁴ (`compute_big.py`).
- Smooth cutoff: weight exp(-(l/b)²), summed to l = 6.5b. The truncation error is below e^{-42}.

## 4. Results for c, the coefficient of ln b in S_edge

Definition: S_edge = ½ Σ_l w_l (2l+1) ln v_l, with v_l in units eps = 1.

| smearing | cutoff | c | how obtained | other terms present |
|---|---|---|---|---|
| δ = eps | hard, L = b | **0.667 ± 0.003 (= 2/3)** | analytic decomposition + fit of the small remainder | b² ln b, b², b ln b, b, **-½ ln ln b**, 1/ln b, ... |
| δ = eps | smooth e^{-(l/b)²} | **1.333 ± 0.003 (= 4/3)** | same | same kind; ln ln coefficient also ≈ -½ |
| δ = 0.1 b | hard | **-24.0338** | analytic, from the large-l expansion; a direct fit agrees to 1e-3 | b² ln b (= -3/2), b², b ln b (= -3), b |
| δ = 0.1 b | smooth | **-23.0338** | analytic; a direct fit gives -23.06 to -23.12 and is drifting toward it | |
| δ = 0.05 b | hard / smooth | -99.040 / -98.040 | same | |
| δ = 0.03 b | hard / smooth | -276.819 / -275.819 | same | |

### Case δ = κb

Here v_l = b⁻⁴ g_l(κ) exactly. To better than 1e-13 for l ≥ 30/κ,

    ln g_l = ln(l(l+1)/(l+½)) + C + D/(l+½)² + O((l+½)^-4),

with no 1/s or 1/s³ terms (fit coefficients < 1e-10).

Euler-Maclaurin (hard cutoff) and Mellin (smooth cutoff) arguments then give exactly:

    c_hard = 5/24 + D,    c_smooth = 29/24 + D,

D(κ) = -24.24214 (κ = 0.1), -99.24810 (0.05), -277.02710 (0.03). This is D ≈ -1/(4κ²) + 3/4 + O(κ²), so

    c_hard ≈ 23/24 - 1/(4κ²),    c_smooth ≈ 47/24 - 1/(4κ²).

The coefficient is dominated by the UV tail l > 1/κ, where v_l ∝ l (1 - 1/(4κ²l²)). It is **strongly non-universal**: it depends on κ and on the smearing shape through H''(0)/H(0). Direct fits of S(b) reproduce c_hard to 1e-3 once enough 1/b^k terms are included (`fitK.out`). With b ≤ 2000 and no 1/b terms they miss by up to 15%.

### Case δ = eps

S splits as S_A + M + D:
- **S_A** = ½Σ w(2l+1) ln(l(l+1)/(4π b⁴)). This piece is exact. Its c is 2/3 for the hard cutoff and 4/3 for the smooth one (Euler-Maclaurin / Mellin; a fit to b = 2×10⁴ gives 0.666666 and 1.33334).
- **M** = Σ w (l+½) ln(e^q K_0(q)), the leading scaling function. It is a function of l/b only. Its expansion contains **no ln b term**, but it does contain **-(11/24) ln ln b** plus a series in 1/ln b. These come from the small-y end, where e^q K_0 ≈ 2 ln(2/y) - γ. This was verified by summing to L = 10⁷ (hard) and 3×10⁶ (smooth): fitted c(ln L) = (0.0 ± 3)×10⁻⁵ and c(ln ln L) = -0.4588 / -0.4577 (`model_sum*.out`).
- **D** = the remainder. It is small (1.98 → 1.76 over b = 20 … 2×10⁴). Its free fits give ln ln coefficient -0.043. Theory predicts -1/24 = -0.0417, from ψ(l+1) - ln(l+½) ≈ 1/(24(l+1)²). Its ln b coefficient is |c_D| ≤ 0.003 across bases and ranges (`fitE3.out`).

Total: c = c_A + 0 + c_D = 2/3 (hard) or 4/3 (smooth). S also carries an extra **-½ ln ln b** term and 1/ln b corrections.

**Why naive fits fail.** Fitting S(b) directly with {b² ln b, b², b ln b, b, ln b, 1} ± {1/b, ln ln b, 1/ln b} over b = 20 … 2000 gives c anywhere from 0.33 to 1.06 (hard) and 1.10 to 1.51 (smooth), depending on the basis (`fitE.out`). The ln ln b and 1/ln b terms cannot be separated from ln b over this range without the analytic decomposition.

## 5. Comparison with the hypotheses

1. **"v_l ∝ (l(l+1)/b²)^{α'} exactly":** false in both smearings.
   - The b-power is b⁻⁴ (dimensional), not b^{-2α'}.
   - The l-dependence carries ln(b/(lδ)) (δ = eps) or crosses over to ∝ l (α_eff → ½) for l > b/δ.
2. **c depends on the regulator.**
   - Changing the cutoff from hard to smooth shifts c by +2/3 (δ = eps) or +1 (δ = κb).
   - With a smooth cutoff, c also depends on the units of v_l: multiplying v_l by b^p shifts c by -p/3. The hard cutoff with L = b/eps exactly is immune to this, because Σ_{l≤L}(2l+1) = L² + 2L has no constant term.
   - In the δ = κb family, c ≈ -1/(4κ²) runs without bound.
3. **The +2/3 coincidence.** The value c = +2/3 found for δ = eps with the hard cutoff agrees numerically with the zeta-function value (2/3)α' for α' = 1. It does **not** come from the zeta mechanism. It arises because, with a hard cutoff, any v_l ∝ l(l+1) × b^{-β} gives c = 2/3 for every β, and the scaling-function part happens to contribute no ln b. The same physics with a smooth cutoff gives 4/3.
4. **ln ln b terms are present for δ = eps.** A "c" read off without them is ill-defined at b ≤ 2000.

## 6. Reliability

- **Solid:**
  - Formula (1)/(2) and its normalization: three independent derivations agree to 15 digits.
  - The numerical v_l: ≤ 2e-13 against mpmath.
  - The δ = κb values of c: analytic formula plus a converged large-l expansion, confirmed by direct fits to 1e-3.
  - The absence of ln b in the scaling part M: checked numerically to 3e-5 out to L = 10⁷.
- **Less solid:**
  - c_D for δ = eps rests on fits of a slowly varying remainder over b ≤ 2×10⁴. The bound |c_D| ≲ 0.003 relies on the theory that D contains only {const, 1/b, ln ln b, 1/ln b}. The predicted -1/24 ln ln coefficient is reproduced (-0.043), which supports that theory.
  - The Euler-Maclaurin / Mellin arguments are standard, but I did not write them up as a formal proof.
- **Not covered:** this check is the static t = 0 sphere in flat space with radial-only smearing. Angular smearing, null-cone data, or the paper's cos(πnr/D) profiles would change the UV tail and therefore c. This is especially true in the δ ∝ b family.

## Files and how to reproduce

Run from this folder with Python 3, numpy, scipy and mpmath:

    python3 verify_formula.py   # formula checks (mpmath, ~2 min)
    python3 check_vl.py          # accuracy of vl.py
    python3 compute.py           # -> data.npz (~2 min)
    python3 compute_big.py       # -> data_big.npz (b up to 2e4)
    python3 fitK.py              # delta = kappa b: expansion, predicted c, direct fits
    python3 fitE.py              # delta = eps: naive fits (unstable)
    python3 fitE2.py; python3 fitE3.py   # delta = eps: decomposition S_A + M + D, fits of D
    python3 model_sum.py; python3 model_sum_smooth.py   # scaling part M to L = 1e7: no ln L, -(11/24) ln ln L
    python3 lfit.py              # l-dependence at fixed b
    python3 check_factorized.py  # factorized formula vs exact

- `vl.py`: library that computes g_l = b⁴ v_l.
- `*.out`: the outputs quoted above.
- `check_vl.out` was produced with the earlier default step h = 0.02. Production runs use h = 0.01.
