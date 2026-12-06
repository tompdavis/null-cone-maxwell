# History

A running log of what was asked, what was done, and what changed. Newest entries at the bottom.
All times Europe/London, 6 December 2026 unless noted. "Doc" is the Claude Doc
"Does null-cone quantum gravity regulate QED?" (sections cited as §n).

## 1. Starting question (12:50)
Tom: does Chandrasekaran's paper (arXiv:2611.34924) have a natural length scale that cuts off vacuum QED,
giving something like renormalization in the sense of Tao's smoothed sums (zeta(-1) = -1/12)?
- Read the paper in full. It is vacuum gravity only. Scale: s = A/(4 G hbar). UV suppression from
  focusing, e^{-Xi}, finite at fixed G_N but divergent when expanded in G_N. QED appears only as a
  fixed-background contrast (App. F.4) and in footnote 17 (ADM 1960; Isham-Salam-Strathdee 1971).
- Own extrapolation (Doc §3-7): effective cutoff between l_P and sqrt(l_P R); photons would enter the
  focusing factor through T_kk; log divergences of QED become Tao-like; power divergences and the vacuum
  energy do not.

## 2. Gauge fields on diamonds (13:13-13:24)
- A phase on each diamond linked to neighbours is lattice gauge theory and gives Maxwell; a real scalar gives
  Klein-Gordon. Not new (Wilson 1974; Donnelly-Freidel 2016).
- Two routes: internal U(1) fibre (no compactification, Maxwell put in by hand) vs Kaluza-Klein (Maxwell
  from gravity, but needs a stabilized circle). Tom prefers avoiding compactification: internal fibre.
- Correction made in chat: compact U(1) allows monopoles, it does not require them to be observed.

## 3. The Sen-coefficient test (13:26-13:37)
- Idea: the paper reproduces Sen's pure-gravity log correction (c_M = 106/45). A photon must shift
  Sen's C_local by -26/90, i.e. c_M = 199/90 (Doc §8). Theoretical test, not empirical.
- Split (our reading, not Sen's): +4/90 bulk polarizations, -30/90 contact/edge term.
- First corner calculation (Doc §9): C_edge = -a'(chi/6 - 1) + z0; Sen needs a' = 1, z0 = -1.

## 4. Team calculation and repository (13:43-14:17)
- Wrote SPEC.md; two helper agents ran the numerics (C) and literature (D); this repo was created by Tom.
- A: null-cone Maxwell phase space, corner pair (alpha, Phi_S), memory formula; a' = 1 for a paper-like
  state (derivations §2).
- C: brute-force edge sum has no regulator-independent log coefficient (2/3 hard cutoff, 4/3 Gaussian).
  CHANGED our claim: the edge/bulk split is scheme dependent; only the total is universal.
- D: Donnelly-Wall and Ball-Law-Wong support a' = 1, z0 = -1. CORRECTED Doc §8: Sen's -(D-4)/2 n_V term
  is from chemical potentials, not gauge zero modes.
- Result at this point (Doc §10): pass or fail hinged on the measure for one zero mode (ultralocal vs Haar).

## 5. Tom's challenge on cutoff independence (14:18)
- "Isn't cutoff independence the point of the paper?" Yes: the total coefficient is universal; our use of
  zeta/heat-kernel regularization is a stand-in for the paper's physical truncation. Recorded as the main gap.

## 6. Measure test (14:20-14:24)
- The paper uses Haar only for charges that are summed over (rotations, 5.89) and a Hessian zero mode with
  the determinant's inner product for a fixed charge (area, D.56-D.65). Sen fixes Q, so Q follows the area.
- Coulomb zero mode: Jacobian J_Q ∝ b/l_P (+1), mode removal (-1), net 0. Photon total -26/90, c_M = 199/90.
- Verdict: conditional pass (three conditions, derivations §4, Doc §11).
- CHANGED: the failing alternative's value in Doc §10 (+64/90) is not reproduced in this bookkeeping; marked
  undetermined.

## 7. Next (14:25)
- Tom asked for checkpoint commits and this history file, and to proceed to the harder calculation:
  the corner sum with the paper's physical truncation (photon T_kk in the focusing factor, clock bound)
  instead of heat-kernel regularization (workstream G).

## 8. The harder calculation: the paper's physical truncation (14:25-)
- Read the paper's App. D.3. The truncation is a budget on the focusing functional, sum n_i nu_i <= Q_*,
  not a sharp cutoff; it gives log d(s) <~ (s Q_*)^{3/4}.
- Derived (scaling level): photons enter the same budget with the same nu scaling as gravitons, so the
  diamond's Hilbert space stays finite with a photon. No separate regulator needed (derivations §5.2).
- The budget's characteristic wavelength is sqrt(l_P b), matching the estimate in Doc §3.
- CHANGED our understanding: the paper does not compute its Sen coefficient from this truncation. It uses the
  heat kernel with a proper-time cutoff at l_P (its §5.5). So "redo the sum with the physical truncation"
  is not something the paper does even for gravity.
- New open question, about the paper itself: do zero-point fluctuations count against the focusing budget?
  If not (R1), the Sen test passes as in §6. If so (R2), the logarithmic window shrinks to
  sqrt(l_P b)..b and every coefficient halves, including the paper's own 106/45.

## 9. Zero-point focusing (14:32-)
- Tom: try the calculation; then write up, read, and perhaps email the author.
- Read the paper's sections 5.1-5.2 and App. C. The clock includes zero-point shear by construction; the paper
  says its vacuum expectation can diverge and argues existence of the diamond state at fixed resolution only.
  So the answer to R1 vs R2 is R2, on the paper's own equations.
- Numerics (checks/H-zero-point): <Xi> = 0.030 kappa N^2 L^2 / s; the probability of O(1) focusing drops from
  0.87 to < e^-21 as <Xi> goes from 0.8 to 3.1. Threshold wavelength ~ 0.3 sqrt(l_P b).
- CHANGED: section 8's framing. It is not open whether zero-point counts; it does. What is open is whether
  the heat-kernel logarithm, which uses modes down to l_P, is consistent with a diamond whose states are
  non-vacuum-like below sqrt(l_P b). We did not show the coefficient halves.
- Status of the photon test: zero-mode correction 0 (derived); finiteness with photons (scaling level);
  c_M = 199/90 conditional on the same assumption the paper makes for its own 106/45.
