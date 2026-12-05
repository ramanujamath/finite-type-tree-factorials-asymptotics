# Second-order asymptotics and discrepancy for finite-type tree factorials

Anonymous. Working version, 31 October 2026, prepared for *Annales Mathématiques Blaise Pascal*.

Logarithmic factorials w_s(n) on weighted rooted trees with finitely many branching types (Bhargava's
generalized factorials; Amini's tree factorials), with summatory function F_s(N) = Σ_{n<N} w_s(n).

**Main results**
- **Lemma 3.2.** Uniform logarithmic error: 0 ≤ c_s n − w_s(n) ≤ C log(n+1), where c_s is the valuative capacity.
- **Theorem 3.4.** Discrepancy O(log N / N), uniformly over all boundary cylinders, for every energy minimizer.
- **Theorem 4.1.** For a strongly connected type graph, F_s(N) = (c_s/2)N² − bN log N + O(N). In the
  nonarithmetic case the linear coefficient is a constant (v_s + κ) with an o(N) error.
- **Theorem 5.1.** In the arithmetic case the linear coefficient is v_s + Ψ(log N − θ_s), with Ψ continuous
  and periodic, a power-saving O(N^{1−η}) error, and a modulus of continuity ε(1 + |log ε|).
- **Theorem 6.1.** b = 1/(2δ), where δ is the dimension of the equilibrium measure in the metric
  e^{−[ξ,ζ]}. Also b ≥ 1/(2D), with D the Hausdorff dimension of the boundary, and the equality case is
  characterized.
- **Section 7.** An effective averaged formula for κ and expansions of the finite diameters.

**Examples** (Section 8): the Fibonacci digit set (no consecutive ones in base p), with c = √2 and
b = 1/(√2 h); edge lengths 1, 3, 3, with exact dyadic formulas and a nonconstant periodic term; a two-type
arithmetic example with a zero lag; and the regular binary tree.

## Contents
- `paper/AMBP_Manuscript.pdf`: the manuscript (21 pages).
- `verification/verify_examples.py`: computes the tree factorials from the merge rule (2.1) and checks
  them against an independent dynamic-programming solution of the energy recurrence (2.2). It also checks
  every explicit formula in Section 8 exactly: the capacities, Proposition 8.1 for k ≤ 13 and its
  boundary values, (8.1), (8.2), det(I − B(z)) for the two-type example, π, g, h̄, and the binary-tree
  values. The run also prints the bound in Lemma 3.2 and numerical approximations to Ψ(0) and Ψ(log 3).
  Requires `sympy`; runs in under a second.
