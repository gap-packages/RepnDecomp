# A Lean formalization plan for RepnDecomp

The goal is to check the mathematical claims in *Decomposing Linear Representations of Finite Groups* and the assumptions made by their GAP implementations. The first milestone pairs a correction to equation (7) with a known implementation bug. Both have small, exact witnesses. [Paper, arXiv:2007.02459v2](https://arxiv.org/abs/2007.02459v2)

The workflow comes from a study of Clojure’s core. Model one routine in Lean, write an independent specification, and try to prove that the two agree. When a proof stalls, look for a concrete input. Check that input against the printed formula and replay it in the original program before attributing the discrepancy to either. Record the paper version, GAP version, package commit, and exact input with each result. [Original article](https://s.conao3.com/blog/2026/e4f733) · [Hacker News discussion](https://news.ycombinator.com/item?id=50642939)

## 1. Correct and formalize the averaging operator in §4.2

Start a local Lean 4/mathlib project for finite groups and finite-dimensional complex representations. For representations $\rho$ and $\tau$ and a linear map $B$ from the space of $\rho$ to that of $\tau$, define

$$
S(B)=\sum_{g\in G}\tau(g)B\rho(g^{-1}).
$$

Equation (7) calls this sum a projection. Take $G=C_2$ with both representations trivial and one-dimensional. Then $S(1)=2$ and $S(S(1))=4$, contradicting idempotence. The normalized operator $P=S/|G|$ gives the projection.

Prove that $\tau(h)S(B)=S(B)\rho(h)$ for every $h$, and that $S(B)=|G|B$ whenever $B$ already intertwines the actions. Deduce $S^2=|G|S$ and that $P$ is a projection onto the space of intertwiners. Check the counterexample in Lean as well. Explain why the GAP search can use the unnormalized sum: scaling by a nonzero complex number preserves rank, and the routine checks rank before returning. [Equation (7)](https://arxiv.org/pdf/2007.02459#page=21) · [GAP rank check](lib/isomorphism.gi)

## 2. Reconstruct the class-order bug fixed in PR #32

Specify character multiplicity by the inner product over all group elements. Model the optimized computation by summing over conjugacy classes with their sizes as weights. Give each term both character values at the same representative. Treat the correspondence between a character-table column and a group conjugacy class as explicit data.

Prove equality with the group-element sum and invariance under simultaneous reordering of the classes and their data. Then model the old positional lookup and replay the two $S_4$ cases from the regression test. One swaps two table columns relative to the group ordering. The other places the identity class last, exposing the assumption that the first character entry gives the degree. Run the witnesses on the parent of `614f468` and on `614f468`, and compare the observed results with the model. [PR #32](https://github.com/gap-packages/RepnDecomp/pull/32) · [GAP regression](tst/classorder.tst)

**First milestone.** Finish steps 1 and 2 with kernel-checked Lean proofs, the exact paper counterexample, and a GAP replay of the historical bug and its fix.

## 3. Certify a returned decomposition

Given the original representation $\rho$, a proposed block representation $\tau$, and a change-of-basis matrix $A$, check that $A$ is invertible and that $\tau(s)A=A\rho(s)$ for each generator $s$. Prove that the identity extends to every group element. Require evidence of irreducibility for each proposed block to conclude that the result is an irreducible decomposition.

Exercise both the Serre and alternate GAP methods on an input containing repeated irreducibles. Check each output against the original action, allowing different bases for the same decomposition. Draw on the deterministic fixtures in PR #29, particularly those for isomorphism and centralizer coordinates. [PR #29](https://github.com/gap-packages/RepnDecomp/pull/29)

## 4. Verify the optimized computations

- **Subgroup-chain summation (§3.2.3).** Prove equality with direct enumeration, making the coset convention and matrix multiplication order explicit. Include the trivial group and an example with noncommuting images.
- **Kronecker action (Prop. 4.1).** Fix the paper’s row-wise flattening convention and verify on matrix units that the tensor-product formula computes $B\mapsto\tau(g)B\rho(g^{-1})$.
- **Orbit summation (§4.4).** Relate the sum over distinct orbit points to the full group sum using the stabilizer size. Deduce the intertwining and rank properties used in the memory-constrained method.

For each optimization, pair its theorem with a small exact GAP comparison. Reuse fixtures from PR #29 where they exercise the claim. Preserve the smallest witness for each discrepancy alongside the theorem statement and the observed GAP result. [Paper, chapters 3–4](https://arxiv.org/pdf/2007.02459)
