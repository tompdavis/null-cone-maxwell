# null-cone-maxwell

Does coupling a U(1) gauge field to Chandrasekaran's null-cone quantization of gravity
([arXiv:2611.34924](https://arxiv.org/abs/2611.34924)) reproduce Sen's logarithmic correction to
Schwarzschild entropy with one photon ([arXiv:1205.0971](https://arxiv.org/abs/1205.0971))?

Target: C_local = 398/90, i.e. c_M = 199/90 in the paper's variables (pure gravity: 106/45).

## Where things are
- `SPEC.md`: goal, workstreams, conventions, current status.
- `derivations/null-maxwell-corner.tex`: Maxwell phase space on the null cone, corner pair, flux spectrum, charge zero mode. LaTeX source, not yet compiled here.
- `checks/C-numerics/`: vacuum variance of radial E-field multipoles on a sphere and the regulator dependence of the edge log coefficient (scripts + outputs).
- `notes/D-literature.md`: what Donnelly-Wall, Ball-Law-Wong, Kabat, Sen and Riello-Schiavina say, with equation numbers and verification flags.

## Current result
Conditional pass. Applying the paper's own fixed-charge zero-mode prescription (its eqs. D.56–D.65) to the
Coulomb mode gives a Jacobian J_Q ∝ b/l_P (+1) and a removed mode (-1): net zero, so the photon contributes
the local coefficient -26/90 and c_M = 199/90, Sen's value. Conditions and caveats are in
`derivations/null-maxwell-corner.tex` §4. Photons obey the paper's focusing budget, so the Hilbert space stays finite (§5). Open: whether zero-point
fluctuations count against that budget; if they do, the log window halves for every field, gravity included.
See `HISTORY.md` for the full sequence of results and corrections.

## Ground rules
Separate what a source states from our own derivation and from assumptions. Every number has a script.
A result that contradicts the target is a result.
