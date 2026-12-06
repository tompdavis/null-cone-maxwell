# D. Literature check (workstream D)

Method: WebSearch + WebFetch of arXiv abs/pdf/html. WebFetch returns a model summary of the paper text,
so "quoted" equations below are transcriptions by that summarizer from extracted PDF text. Tags used:

- [V2] the same equation/statement came back consistently from two independent fetches.
- [V1] seen in one fetch only. Check against the PDF before you rely on it in the doc.
- [OWN] my own derivation or arithmetic, not stated in the source.
- [NOT FOUND] the source does not contain it, as far as the fetched text shows.

Equation numbers are the arXiv versions' numbers as reported by the fetch.

---

## 1. Donnelly–Wall edge modes

### 1a. arXiv:1412.1895 (PRL 114, 111603 (2015)), "Entanglement entropy of electromagnetic edge modes"
- Edge variable: the normal electric field E_perp on the entangling surface. Gauss's law forces E_perp to agree
  on both sides, so rho commutes with E_perp and
  S = ∫ DE_perp p(E_perp) [ -ln p(E_perp) + S(rho_{E_perp}) ]   (eq. 3) [V1]
  The edge modes are "classical solutions determined by the electric field normal to the entangling surface" (abstract) [V2].
- Mode expansion: E_perp = Σ_n E_n psi_n(x), where psi_n are eigenmodes of -∇²_T on the transverse surface T with eigenvalues lambda_n (eq. 5) [V1].
- Z_edge = ∫ DE_perp e^{-I(E_perp)} (eq. 4), with on-shell action
  I(E_perp) = (1/2)∮ A∧⋆F = Σ_n β E_n² / (2 lambda_n ln(ε^{-1}))   (eq. 7) [V1; same form as 1506.05792 eq. 72, V2].
- Result: Z_edge is a det' of (−∇²_T)^{1/2} with prefactors (eq. 9; the extraction garbled the bracketing).
  This is a scalar on the surface with the "wrong" power of the determinant, i.e. a negative scalar.
- Sphere: S_anom ~ −31/45 ln r (eq. 12), S_therm ~ −16/45 ln r (Dowker, eq. 13), S_edge ~ ln Z ~ −1/3 ln r (eq. 14) [V1].
- Constant mode: "The mode with constant E_perp has an infinite energy in flat spacetime, and hence vanishes exactly" [V1].
  The measure excludes n = 0 (eq. 8).
- Curved space: the paper says the result "can easily be generalized to curved spacetimes" and defers this to the PRD companion.

### 1b. arXiv:1506.05792 (PRD 94, 104053 (2016)), "Geometric entropy and edge modes of the electromagnetic field"
- Edge mode: "the unique static classical solution of the form E = ∇φ with the boundary condition ∇_⊥φ = E_⊥" (Sec. VI) [V1].
  The paper never calls this a Coulomb solution, but the kernel is effectively the Neumann Green's function of the static problem.
  - Rindler: φ_n = r K_1(√lambda_n r) (eq. 73).
  - S¹×H³: the edge solution solves ∇²φ = 0 with ∂_u φ = E_⊥ at the wall (eqs. 89, 93).
- Action and measure [V2]:
  - I(E_⊥) = Σ_n β E_n² / (2 lambda_n ln(ε^{-1}))   (eq. 72)
  - Z_edge = ∫ DE_⊥ e^{-I}   (eq. 56)
  - DE_⊥ = N^{-1/2} Π_{n>0} q^{-1} (Vol(F)/N)^{1/2} dE_n   (eq. 80)
  - The discrete definition (eq. 75) sums only over configurations with zero total flux through the surface.
- The variance of E_n is proportional to lambda_n / (β ... ln ε^{-1}). The operator is the scalar Laplacian Δ_0^F on the entangling surface.
  - [OWN] In the SPEC's notation this is v_l ∝ lambda_l^1, i.e. a' = 1.
  - Sphere version (Sec. VII): I(E_⊥) = Σ_{lm} β ε² ln(ε^{-1}) E_{lm}² / (l(l+1) r²)   (eq. 96) [V1]. The sums in (90)–(91) run over l > 0.
- Final form, general B×F geometry (eq. 82) [V2 for structure]:
  Z_edge = Z_E [ (ln ε^{-1}/β)^{1/2} (2π Vol(F))^{1/2} / q · det(Δ_0^F)^{-1/2} ]^{-χ(B)}
  The determinant appears with a positive power, hence "negative scalar".
- Total-charge / constant mode:
  - It is treated separately as a sum over quantized flux: Z_E = Σ_{E ∈ q_B Z} e^{-½ Vol(B) E²}   (eq. 36) [V2], where q_B = q/√Vol(F).
  - The constant mode's "value is quantized in multiples of the fundamental charge q_B" [V2].
  - In (75) the non-constant sector has zero total flux.
- Kabat:
  - Contact term: Z_χ = [ √(2π V_F)/q · det'(Δ_0^F)^{-1/2} ]^{-χ(B)}   (eq. 38) [V2]. This is a scalar on the entangling surface with the opposite sign.
  - Matching condition: Z_edge Z_{D/N} = Z_χ Z_E   (eqs. 45/58) [V2], with Z_{D/N} = (ln ε^{-1}/β)^{χ/2}   (eq. 52) [V2].
  - The paper says the leading divergence agrees with Kabat. It does not re-quote Kabat's formula.
- Sphere log:
  - S_anom ~ 4a ln(ε/r)   (eq. 84)
  - S_edge ~ ln Z_edge ~ (1/3) ln ε   (eq. 98) [V2]
  - So the edge sector gives −1/3 × ln(r/ε): a negative coefficient of the log of the size. Combined with the thermal −16/45, this gives −31/45.
  - Sec. VII does not show the zeta-function step or how the l = 0 mode feeds into the −1/3 [NOT FOUND in the fetched text].
- Geometry:
  - The general setup is B×F: a 2D base B with a bifurcate Killing horizon and a compact Euclidean section, times a compact F.
  - Worked examples: Rindler, dS₂×F, S¹×H³ (the conformal map of the sphere entangling surface).
  - Schwarzschild is mentioned as being in the class of static spacetimes with bifurcate Killing horizons, but it is not B×F and is not computed.
  - "In more general geometries, it is not clear whether such a division is possible" [V1].
  - Discussion of G renormalization: S_BH = A/4G(Λ) + S_matter (eq. 100). A negative S_edge antiscreens G.

### 1c. Important cross-check: arXiv:2403.14542 (Ball, Law, Wong, JHEP09(2024)032), "Dynamical edge modes and entanglement in Maxwell theory"
- Canonical edge pair on the entangling surface: Ω = ∫_Σ δÃ^i δẼ_i + ∫_{∂Σ} δα δE_⊥   (eq. 1.3) [V2], with [α_k, E_{⊥,k}] = i.
  α is the boundary gauge parameter (Goldstone of large gauge transformations).
- Edge Hamiltonian: H_edge = ½∫_{∂Σ} E_⊥ K^{-1} E_⊥   (eq. 2.43) [V2], where K is the Dirichlet-to-Neumann operator.
  - Horizon limit: K ↔ (log ε^{-1}/κ) Δ_{∂Σ}   (eq. 2.72) [V2]. This gives variance ∝ Δ again, so [OWN] a' = 1.
- Edge partition function:
  Z̄_edge(β) = q/(2π μ √V_{∂Σ}) · det'( log ε^{-1} Δ_{∂Σ} / (2π κ μ² β) )^{1/2}   (eq. 3.13) [V2]
  This is (the reciprocal of) a compact scalar with radius 1/q, *including its zero mode*.
- Sphere, D = 4:
  - S_EE ~ −31/45 log μR   (eq. 4.11)
  - bulk −16/45   (eq. 4.12)
  - log Z̄_edge ~ −1/3 log μR   (eq. 4.15)
  - The paper says the DW edge term is (the reciprocal of) a 2D scalar *minus its zero mode*, which would give log Z^DW_edge ~ +2/3 log μR   (eq. 4.14, written with "?∼").
  - Quotes: "for the 2D scalar it is log Z(S²) ∼ (1/3) log μR"; "the zero mode contributes + log μR on its own".
  - So the −1/3 needs the constant (total-charge) mode, through dividing by the volume of constant gauge transformations. The normalized zero mode f_0 = V^{-1/2} produces the prefactor q/(μ√V) ∝ 1/(μR).
- [OWN] Arithmetic check:
  - With Δ eigenvalues l(l+1)/R², ½ log det'(Δ/μ²) = −½ζ'(0) − ζ(0) log μR. Here ζ is the zeta function of the S² Laplacian over l ≥ 1, at unit radius.
  - ζ(0) over l ≥ 1 is −2/3 (= χ/6 − 1), which gives +2/3 log μR.
  - The prefactor 1/(μ√(4πR²)) gives −log μR.
  - Total −1/3 log μR.
  - This is exactly the SPEC's C_edge = −a'(χ/6 − 1) + z0 with a' = 1, z0 = −1. The literature therefore supports a' = 1 and z0 = −1, with z0 coming from the normalizable constant mode.
- Tension to flag [UNRESOLVED]:
  - DW 1506.05792 also states −1/3 (eq. 98) while excluding l = 0 from the sums in (90)–(91).
  - BLW argue that, taken literally, DW's object gives +2/3, and that DW's measure differs by an anomaly-dependent factor (BLW eq. 5.12; DW "state that this anomalous factor can be safely neglected").
  - DW's Z_E and N^{-1/2} factors (eqs. 36, 80–81) may supply the missing −1. I could not confirm this from the fetched text.
- Scope:
  - Lorentzian/canonical: H_DEM ≅ H_bulk ⊗ H_edge (eq. 3.1) and Tr e^{−βH} (eq. 3.2).
  - Explicit examples: de Sitter static patch (any D) and 2D. The general analysis covers static spacetimes with a bifurcate Killing horizon (Secs. 2.4–2.5).
  - Schwarzschild is not worked out [V1].

---

## 2. Kabat, hep-th/9503016 (Nucl. Phys. B453 (1995) 281)
Introduction, unnumbered displays [V2]:
- βF_gauge = ½ log det( g^{μν}(−□+m²) − R^{μν} + (1−1/ξ)∇^μ∇^ν ) − log det(−□+m²)
  Feynman gauge ξ = 1, two ghost scalars.
- βF_gauge = (d−2) βF_scalar + β∫_{ε²}^∞ ds ∫_{x(0)=x(s)∈horizon} Dx(τ) ... − β A_⊥ ∫_{ε²}^∞ ds (4πs)^{−d/2} e^{−sm²}
- After evaluation on the cone with angle β:
  βF_gauge = (d−2) βF_scalar + A_⊥ (2π − β) ∫_{ε²}^∞ ds (4πs)^{−d/2} e^{−sm²}
- The contact term is "an integral over particle paths which begin and end on the horizon". It "does not admit a thermal or state counting interpretation" and "is not present in the entropy of entanglement" [V2].
- Value [OWN, from S = (β∂_β − 1)(βF)|_{β=2π}]:
  - S_contact = −2π A_⊥ ∫_{ε²}^∞ ds (4πs)^{−d/2} e^{−sm²}
  - In d = 4, m → 0: S_contact = −A_⊥/(8π ε²).
  - The two transverse polarizations give +A/(24π ε²), so S_gauge = −A/(12π ε²).
- For the planar (Rindler) horizon Kabat's term has no log piece. The −1/3 log for a sphere arises once the surface is curved (DW eq. 38: Z_χ ∝ det'(Δ_0^F)^{+1/2...}). Kabat's paper itself gives no log coefficient [NOT FOUND].

---

## 3. Sen, arXiv:1205.0971 ("Logarithmic Corrections to Schwarzschild and Other Non-extremal Black Hole Entropy in Different Dimensions")
- Eq. (1.2) [V2]: C_local = (1/90)(2n_S − 26n_V + 7n_F − (233/2)n_{3/2} + 424)
- Eq. (1.1) (microcanonical): S_mc = S_BH + ln a [ C_local − ½(D−4) − ½(D−2)N_C − ½(D−4)n_V ]
- Eq. (1.4) (mixed): S_mixed(M,Q) = S_BH(M, J=0, Q) + ln a ( C_local − ½(D−4) − ½(D−4)n_V )   [V1 for exact bracket]
- The −½(D−4)n_V term vanishes in D = 4 [V2]. Its origin is NOT gauge-field zero modes. It comes from the Gaussian integral over the n_V chemical potentials μ_α, of width Δμ_α ∼ a^{−(D−4)/2} (eq. 3.11), when converting the grand-canonical Z to fixed charge [V2].
- Gauge-field zero modes:
  - The paper never discusses them [V2: searched every occurrence of "zero mode" and "gauge"].
  - Its only zero modes are metric translational/rotational modes: ln Z_zm = (D/2) n_T ln a + n_T ln(L/a) (eq. 2.40). There are no rotational zero modes for the Euclidean black hole.
  - The −26/90 per vector is purely the local heat-kernel (a_4, Seeley–DeWitt) coefficient of vector + ghosts. It enters (2.27) as (n_V − 1) because the background Maxwell field is counted separately.
- No mention of edge modes, Kabat, contact terms or Donnelly–Wall [V2]. Boundary heat-kernel terms appear only for the artificial confining box, which is removed by subtracting Z_0.
- Ensemble: microcanonical adds −½(D−2)N_C (= −1 in D = 4); singlet adds −3.
- [OWN] With the SPEC's −26/90 = +4/90 (bulk) − 30/90 (edge) split: Sen does not make this split. It is an external interpretation, e.g. Solodukhin's review / DW: −16/45 vs −31/45 for the entanglement entropy of a sphere. The SPEC should label it as such.

---

## 4. Maxwell phase space on null surfaces / corners
1. Riello & Schiavina, arXiv:2303.03531 (Ann. Henri Poincaré 2024), "Null Hamiltonian Yang–Mills theory: soft symmetries and memory as superselection". Main reference for a finite null surface.
   - Geometry: Σ ≃ S × I, I = [−1,1], ℓ = ∂_u, with two corners S_in, S_fin.
     - Not a cone with a tip: tips are not discussed [NOT FOUND].
     - E is a function with **E** = tr(E ·) vol_S, i.e. the density is √γ E.
   - Symplectic density (Def. 3.6) [V2]: ω = ( tr(dE∧dA_ℓ) + tr(dF_ℓ^i ∧ dÂ_i) ) vol_Σ, with F_{ℓi} = F_{ui}.
   - Null Gauss constraint (eqs. 4a/5) [V2]: G = L_ℓ E + D^i F_{ℓi} = 0.
     - Abelian solution (eq. 6): E(u,x) = E_in(x) − ∫_{−1}^u du' D^i F_{ℓi}(u',x).
     - Hence E_fin − E_in = −D^i F^∫_{ℓi} (eq. 9): the memory/superselection label.
     - [OWN] In gauge A_ℓ = A_u = 0, F_{ℓi} = ∂_u A_i, so ∂_u(√γ E) = −√γ D^i ∂_u A_i (for a u-independent γ; sign tied to their orientation of E).
   - Flux map (eq. 8): ⟨h,ξ⟩ = −∫_S tr(E^fin ξ^fin − E^in ξ^in).
   - Abelian reduced phase space [V2]: the constraint-reduced space is Ĉ ≃ Â × T*g^S, a global product.
     - Â is the radiative data. T*g^S is a corner cotangent bundle carrying the boundary electric flux; its conjugate is a corner gauge-parameter/phase.
     - The fetched text does not spell out Darboux coordinates [NOT FOUND].
     - After full reduction, the flux superselection sectors are labelled by E on the corners (Thm 2.17).
2. Ball, Law, Wong, arXiv:2403.14542 (above): corner pair (α, E_⊥) with Ω_edge = ∫_{∂Σ} δα δE_⊥ (eq. 1.3).
   - This is on a timelike stretched horizon, not a null surface, but it is the cleanest statement of the corner canonical pair and its quantization.
3. Supporting references (not finite null surfaces):
   - Bhattacharyya, Hung, Jiang, arXiv:1708.05606, "Null hypersurface quantization, electromagnetic duality and asymptotic symmetries of Maxwell theory".
     - Retarded radial gauge A_r = 0 at I+.
     - Zero-mode commutator [d̄_0(z), α_0(w)] = (i/T) δ²(z−w) (eq. 3.6). These zero modes are the soft/corner pair at the ends of the generators.
   - Araujo-Regado, Höhn, Sartini, Tomova, arXiv:2412.14548, "Soft edges". Timelike tube; Ω = ∫_Σ δA∧δ⋆F − ∫_{∂Σ} δΦ δ⋆F (eq. 3.8), calling (Φ, ⋆F|_{∂Σ}) "the edge mode pair".
   - Đorđević et al., arXiv:2609.16400: 3D Maxwell on null boundaries. Not directly applicable.
- I did NOT find a paper writing exactly "∂_v(√q E_⊥) = √q D^A ∂_v A_A in gauge A_v = 0" on a light cone with a tip. The form above is the Riello–Schiavina constraint specialised by me [OWN]. Sign conventions must be fixed in workstream A.

---

## 5. Photon log correction via edge modes in a Lorentzian / Hilbert-space framework
- Closest found: Ball–Law–Wong, arXiv:2403.14542.
  - Canonical Hilbert space H_bulk ⊗ H_edge with dynamical-edge-mode boundary conditions.
  - Reproduces edge −1/3 and total −31/45 for the sphere / dS static patch.
  - Its general setting is static spacetimes with a bifurcate Killing horizon, which includes Schwarzschild in principle.
  - It does not compute Schwarzschild or compare with Sen's −26/90 [V1].
  - Follow-ups: arXiv:2411.02555 (p-forms) and 2501.17912 (de Sitter horizon edge partition functions). These are relevant but I did not check them in detail.
- Grewal, Law, Parmentier, arXiv:2211.16644 (JHEP06(2023)025), "Black hole horizon edge partition functions".
  - Bulk/edge split of 1-loop determinants on static spherically symmetric black holes (DHS formula). The edge part is tied to QNMs and is a path integral on S^{d−1}.
  - The setting is Euclidean with Lorentzian QNM input. Examples: massive vector on Nariai, BTZ. No massless Maxwell Schwarzschild log coefficient was seen [V1].
- Varrin, arXiv:2610.37750: gravity-only SL(2,R) edge-mode quantum reference frames. Gives S = A/4 + 2 ln(A/4) + ... (eq. 4.25). No photon.
- Conclusion: I found no paper that derives the photon's −26/90 (or the edge −30/90) for Schwarzschild in a Lorentzian/Hilbert-space edge-mode framework. Searches were not exhaustive; this is the gap the project addresses.

---

## Bottom line for workstream E
- The literature supports a' = 1: edge variance ∝ Laplacian eigenvalue.
  - DW 1506.05792 eqs. 72, 96.
  - BLW 2403.14542 eqs. 2.43, 2.72.
- BLW also supports z0 = −1, from the normalizable constant (total-charge) mode (eqs. 3.13, 4.14–4.15).
  - Without it, the edge log would be +2/3.
  - DW's own handling of l = 0 is ambiguous (see 1c).
- Sen's −26/90 is a local heat-kernel coefficient. Sen has no edge or zero-mode discussion for vectors. The ±(D−4)n_V/2 term is a chemical-potential (ensemble) effect.
