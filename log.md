# Work log for PC-91484

**Contributor** — Shi Tianle, Independent researcher  
**Tools** — OpenAI Codex (GPT-6), Python, NumPy, SymPy, mpmath and python-flint. The distributed certificate uses only the Python standard library.

This is a retrospective record of the work on the radius theorem, based on the dated research session and its computation results. Times are approximate UTC on 30 December 2026. It is a summary of the activity, not a full session export. No independent expert verdict has been received.

## Research activity

- Before 15:10, the contributor selected PC-91484 and directed an investigation of the seven-equilibrium conjecture. Exploratory numerical searches gave no counterexample. Earlier work on a symmetry case and on a general upper bound did not establish a mass-independent extension of the range in [Xie's issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/15359). Neither earlier draft is a premise of the proof.
- 15:10–15:13. Compared the sources in the README, including the pinned version of Xie's proof. Tested derivative inequalities for smaller separations after scaling the radius to one. Simply inserting smaller distances in the old estimates did not cover the target range. The line through the two other centers supplied a constraint at an equilibrium with negative semidefinite Hessian.
- 15:13–15:16. Explored bounds on the combined relative weight as a function of squared distance to the nearest center. Used numerical grids to choose candidate constants for an affine bound and a derivative estimate. These grids do not certify the result.
- 15:16–15:19. Reduced the directional estimate to corner inequalities and univariate sign tests. Checked the signs using exact rational polynomial expansions. Looked for a nonsymmetric example at squared separation ten times the squared radius. The family with masses increasing in the same order as the opposite squared sides initially gave five points in the tested cases. Reversing the order gave seven at squared sides (20,21,22), masses (22,21,20) and squared radius 2.
- 15:19–15:20. Used high-precision root finding for candidate positions and built disjoint boxes in barycentric coordinates. Verified all 28 boundary faces using 252 exact sign checks, giving a separate existence certificate for each of the seven points. No high-precision root finder is needed to reproduce this certificate.
- 15:20–15:25. Wrote the proof and checked the coefficient table by direct binomial expansion as well as Newton interpolation. Also checked the seven boxes with coordinates obtained from a Euclidean realization of the triangle and an analytic Jacobian. Re-ran the standard-library verifier from the distribution. The two calculation routes were produced in the same AI-assisted session.

## Reproduction and scope

The command **python -I verify.py** checks the matrix of 12 coefficients in Section 1, the endpoint and derivative constants, 177 univariate coefficient entries in Section 5, and 252 strict signs for the boxes in Section 6. The output is in check_output.txt. Exploratory floating-point data do not enter the proof.

The human contributor directed the choice of problem, requested the comparison with existing work and approved attribution and publication. Codex developed the mathematical argument and prepared the tests and draft. This record omits unrelated conversations, private information and local system details. The problem requires expert review.
