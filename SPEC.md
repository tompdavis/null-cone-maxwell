# Spec: Sen-coefficient test for Maxwell in null-cone quantum gravity

Goal: decide whether coupling a U(1) gauge field to Chandrasekaran's null-cone quantization
(arXiv:2611.34924) reproduces Sen's logarithmic correction for Schwarzschild with one photon.

Target (Sen 1205.0971, eqs. 1.2, 1.4; mixed ensemble, D = 4):
- C_local = (424 - 26)/90 = 398/90; paper's variables: c_M = C_local/2 = 199/90, clock exponent 2c_D = 244/45.
- Split of the photon's -26/90: bulk (two polarizations) +4/90, edge (spin-connection / Kabat contact term) -30/90 = -1/3.

Reduction already done (doc section 9): with corner flux-mode variances v_l ∝ (lambda_l / b^2)^{a'} and a
total-charge contribution z0 * log b,

    C_edge = -a' (chi(S)/6 - 1) + z0,   zeta_{Delta_{S^2}}(0) = -2/3.

Sen for all corner topologies requires a' = 1 and z0 = -1.

## Workstreams

| ID | Question | Output | Owner | Depends on |
|----|----------|--------|-------|------------|
| A (done) | Maxwell reduced phase space on a null cone in the paper's conventions: radiative data A_A, null Gauss constraint, corner pair (E_perp, theta). Derive v_l and hence a'. | derivations/null-maxwell-corner.tex §2 | lead (Claude, main thread) | — |
| B | Charge zero mode: does the constant U(1) mode on S give z0 = -1 through the same Jacobian mechanism as the paper's area mode (eqs. 5.90-5.93)? | derivations/null-maxwell-corner.tex §3–4 | lead | A |
| C | Independent numerical check of a': compute the vacuum covariance of the electric-parity E_perp modes on a sphere S of radius b, flux built from transverse modes along a null cone with paper-like widths. Fit the l-dependence of v_l; check the log N factor is l-independent. | checks/C-numerics/ (script + README) | agent | — |
| D | Literature check: (1) Maxwell symplectic structure / edge modes on null surfaces and corners; (2) Donnelly-Wall edge partition function and its log coefficient for a sphere; (3) how Sen treats vector zero modes in D = 4. Quote equations with arXiv ids. | notes/D-literature.md | agent | — |
| E | Assemble: compute C_edge, compare with -1/3, update doc section 9/10. | doc + README | lead | A-D |

## Conventions
- Units hbar = c = 1; Heaviside-Lorentz for Maxwell unless stated.
- S = corner 2-sphere, radius b, area 4 pi b^2; s = A/(4 G hbar); l_P = sqrt(G hbar).
- Paper's null-cone modes: cos(pi n r / D) along generators, real Y_lm on S, same Gaussian width for all l, m (section 4.4).
- Paper equations cited as (x.y) from the v2 HTML; read it at https://arxiv.org/html/2611.34924.

## Rules for every workstream
- Separate clearly: what a source states (with equation number) vs. own derivation vs. assumption.
- Every numerical claim comes with the script that produced it.
- A result that contradicts the target is a result: report it, do not tune toward -1/3.

## Status (6 Dec 2026)
- A: done. alpha' = 1 holds exactly in a paper-like state (l-independent widths), given a covariant corner measure.
- B: reduced to one binary question: measure on the compact zero mode alpha_0. Ultralocal gives z0 = -1 (passes, c_M = 199/90); Haar gives z0 = 0 (fails by exactly 1, c_M = 122/45).
- C: done. Brute-force log b coefficient of the edge sum is regulator dependent; only the covariant scheme is comparable with Sen.
- D: done. Donnelly-Wall and Ball-Law-Wong (2403.14542) support alpha' = 1 and z0 = -1 on stretched horizons. Correction to an earlier statement: Sen's -(D-4)/2 n_V term comes from the integral over chemical potentials, not gauge zero modes.
- Next: F. Liouville measure for the corner pair (alpha, Phi_S), i.e. the Maxwell version of the paper's App. D.1, to decide 3a vs 3b.
- F (done, 6 Dec): measure test. The paper treats a *fixed* corner charge (area) via a Hessian zero mode with the determinant's inner product (D.56–D.65), and uses Haar only for charges that are summed over (rotations, 5.89). Sen fixes Q, so the U(1) mode follows the area treatment: Jacobian J_Q ∝ b/l_P gives +1, mode removal gives -1, net 0 (Sen's beta_A = D/2 - 1 = 1). Photon total = -26/90, c_M = 199/90: conditional pass. See derivations §4 for the three conditions.
- Next: G. Redo the corner sum with the paper's physical truncation (photon T_kk in the focusing factor, clock bound) instead of zeta/heat-kernel regularization.
- G (done at scaling level, 6 Dec): photons enter the paper's focusing budget with nu ~ (|k| + j(j+1)/|k|)/s, the same scaling as gravitons, so the finite-dimensionality argument (D.45-D.46) extends to photons. The budget is Boltzmann-like with scale lambda_* ~ sqrt(l_P b). Finding: the paper computes its own log coefficient with a heat kernel at l_P, not from the truncation. Whether zero-point fluctuations count against the budget (R2) or not (R1) decides whether the log window l_P..b is intact; R2 would halve every field's coefficient, including the paper's 106/45. Open question about the paper itself.
- Next candidates: H. Compute <Xi> zero-point for the paper's Gaussian state and see whether P_D suppresses the one-loop determinant (R1 vs R2). I. Compile the LaTeX. J. Ask the author.
- H (done, 6 Dec): zero-point focusing. By the paper's own (5.4), (5.14), (C.27), zero-point shear enters the clock: reading R2. Numerics: <Xi> = 0.030 kappa N^2 L^2 / s, sharply peaked; overlap of the Gaussian state with the diamond collapses beyond lambda_* ~ 0.3 sqrt(l_P b). Not shown: whether Sen's logarithm (window l_P..b) survives. This is the question for the author.
