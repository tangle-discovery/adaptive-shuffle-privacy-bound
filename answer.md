VERDICT: PROVED

# FMT Theorem 3.1 (arXiv:2208.04591v1) holds for every adaptive sequence of ε0-DP local randomizers

**Statement settled.** For a domain D, let R^{(i)} : S^{(1)} × ··· × S^{(i−1)} × D → S^{(i)}, i ∈ [n], be a sequence of algorithms such that R^{(i)}(z_{1:i−1}, ·) is an ε0-DP local randomizer (pure, δ = 0) for every value of z_{1:i−1}. Let A_s : D^n → S^{(1)} × ··· × S^{(n)} be the algorithm that samples a uniformly random permutation π, then computes z_i = R^{(i)}(z_{1:i−1}, x_{π(i)}) for i ∈ [n] in sequence, and outputs z_{1:n}. Then for every n ≥ 1, every ε0 > 0 and all neighbouring X_0, X_1 ∈ D^n:

  D(A_s(X_0) ‖ A_s(X_1)) ≤ D(P_0(ε0, p) ‖ P_1(ε0, p)) with p = 1/(e^{ε0}+1),

for every distance measure D satisfying data processing on standard Borel output spaces. The scope for general measurable spaces is specified below. Here P_0 = (A+Δ, C−A+1−Δ) and P_1 = (A+1−Δ, C−A+Δ), with C ~ Bin(n−1, 2/(e^{ε0}+1)), A ~ Bin(C, 1/2) and Δ ~ Ber(e^{ε0}/(e^{ε0}+1)).

**Scope and measurability** (stated precisely in [proof.md](proof.md), Sections 0 and 6):
- **Arbitrary measurable output spaces** (the R^{(i)} are Markov kernels). The proof gives the inequality for every hockey-stick divergence H_γ, γ ≥ 0, and therefore for the (ε, δ)-DP profile, the trade-off function (f-DP), every f-divergence and every Rényi divergence.
- **Standard Borel output spaces** (finite, countable, Euclidean, Polish). The proof gives the inequality for every D that satisfies the data processing inequality, through Blackwell's theorem (Dong–Roth–Su 2022, Prop. 2.10).

The argument concerns Theorem 3.1 under the output-space assumptions above. It does not independently check the paper’s later results or figures.

**How the proof avoids the flaw** (details in [proof.md](proof.md), Section 7):
1. **Decomposition.** Every ε0-DP randomizer splits each step as R(x_1^b) = (e p Q^0 + p Q^1 or p Q^0 + e p Q^1) + r M. Every other user then emits user 1's leftover M with the **common** weight r/e, which pure DP guarantees pointwise: max(f_a, f_b)/e ≤ f_c. As a result, user 1 never needs an identity, and the question "is 1 ∈ K?" never arises.
2. **Comparison to the target.** This is done on likelihood-ratio increments, not by a step-by-step post-processing. Each step's increment is dominated in convex order by the increment of a p = 1/(e^{ε0}+1) clone step: the means are equal, and the larger law has no mass inside the smaller law's support interval. Backward induction then handles the adaptive, history-dependent parameters p_t(z_{<t}).

**Checks.** [verify_proof.py](src/verify_proof.py.md) checks the target identity by floating-point enumeration, the convex order on a grid, and the decomposition on 20,000 random instances. [e2e.py](src/e2e.py.md) checks, on 300 random adaptive mechanisms, that the label process matches A_s(X_b) numerically (reported error 2.2e-16) and that H(mechanism) ≤ H(label process) ≤ H(target). Floating-point local searches over the full adaptive space ([numerics.md](numerics.md)) found no violation for n ≤ 4, and the bound is attained with equality at many (ε0, γ).

**Novelty status.** Searches of arXiv/IACR ePrint in December 2026 found the problem still described as unsolved: Su, Cheng and Wang, arXiv:2504.07414v6, Sec. 3.3, write "fundamental and remains unsolved". No earlier proof was found, but the search was not exhaustive.

ANSWER: SETTLED
