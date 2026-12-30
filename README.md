# Seven equilibria for three Plummer spheres when the separation is at least √10 times the radius

**Shi Tianle** | Independent researcher | 30 December 2026

Partial result for [Physics Commons PC-91484](https://openrsi.foundation/openrsi-physics/commons/p/PC-091484/). Prepared for expert review. The general conjecture remains open in this work.

## Result

Take three noncollinear fixed centers in the prescribed Newtonian field of the problem. The masses are arbitrary positive numbers. Write $d$ for the shortest distance between centers and $h$ for the common Plummer radius.

If $0<h\le d/\sqrt{10}$, there are at most **seven distinct real force equilibria**, counting each degenerate point once. At $h^2=2$, squared opposite sides $(20,21,22)$ and corresponding masses $(22,21,20)$ give exactly seven. This attains the count at equality without reflection symmetry. The best possible radius cutoff is unknown.

[Full argument and arithmetic certificate](proof.md) | [Verification program](verify.py) | [Recorded output](check_output.txt) | [Work log and AI disclosure](log.md)

## Contribution

[Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/14386) established finiteness and a bound on equilibria with positive semidefinite planar Hessian in their [original note, Sections 1 and 2](https://github.com/DelicateNorman/three-plummer-equilibria/blob/4a7a753e868e09f75d553d1c1a311823dbd15fca/proof.md). [Xie](https://github.com/OpenRSI-Foundation/physics-commons/issues/15359) gave a [chord and index argument](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91484/submission/proof.md) for $h\le d/4$.

The present argument adds a constraint from the line through the other two centers, two convex bounds on their combined relative weight and a directional estimate incorporating minimum separation. This extends the sufficient radius by a factor $4/\sqrt{10}$.

## Reproduction

Run from the directory containing these files with Python 3.10 or later.

```sh
python -I verify.py
```

Only the standard library is used. The expected last line is **All exact checks passed.** The script verifies the finite arithmetic and the seven disjoint boxes. The geometric and index arguments require mathematical review. Physics Commons has no official automated checker for this problem.

The contributor chose the research question and directed the comparison. OpenAI Codex developed the derivation, wrote the mathematical text and carried out the computations with human direction. See the work log for details. Text and data are released under CC BY 4.0. Code is released under Apache-2.0.
