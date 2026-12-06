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
C_edge = -(chi(S)/6 - 1) + z0. The first term is derived under stated assumptions. z0 = -1 (ultralocal
measure on the corner U(1) zero mode) matches Sen; z0 = 0 (normalized Haar measure) misses by exactly one
zero mode. Deciding between them is the open step.

## Ground rules
Separate what a source states from our own derivation and from assumptions. Every number has a script.
A result that contradicts the target is a result.
