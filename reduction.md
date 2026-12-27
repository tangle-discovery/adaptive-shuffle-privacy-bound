---
kind: evidence
title: Partial result — Theorem 3.1 (finite output spaces) reduces to a two-move "label game" (Conjecture G)
---

# Partial result: reduction of the open statement to a two-move label game

**Status (updated 09:12).** This page records the first route: a reduction to Conjecture G. **Conjecture G is now proved**, and so is Theorem 3.1, in [proof.md](proof.md) (Lemmas 3–5: likelihood-ratio increments and convex order). That proof is more general (densities instead of extreme rays, so infinite output spaces are covered) and does not need Lemma D. The page is kept as a record of the route.

Notation: e := e^{ε0}; neighbouring datasets X_0 = (a, c_2, …, c_n), X_1 = (b, c_2, …, c_n) with a = x_1^0, b = x_1^1
(the c_i are arbitrary and may equal a or b, or each other). "P ≼ Q" for pairs means that the pair (P_0, P_1) is a
garbling of (Q_0, Q_1): one Markov kernel f, the same for both b, has f(Q_b) = P_b. By Blackwell–Sherman–Stein for
dichotomies this holds iff H_γ(P_0‖P_1) ≤ H_γ(Q_0‖Q_1) for every γ ≥ 0, where H_γ(P‖Q) = sup_E P(E) − γQ(E). It then
implies D(P_0‖P_1) ≤ D(Q_0‖Q_1) for every D that satisfies the data processing inequality.
Theorem 3.1 states A_s(X) ≼ P(ε0) := (P_0(ε0, 1/(e+1)), P_1(ε0, 1/(e+1))).

## Step 1 — Canonical refinement (finite case)

Lemma A (Kairouz–Oh–Viswanath 2014; Ye–Barg 2018, Lemma IV.4; FMT Lemma 3.3). Let U be a finite set of inputs and let R be ε0-DP from U to a finite set S.
For each s, the vector v_s = (R(u)(s))_{u∈U} lies in the cone K = {v ≥ 0 : v_u ≤ e·v_{u'} for all u, u'}. The extreme rays of K are
w_T = (e^{[u∈T]})_{u∈U}, for T ⊊ U (T = ∅ gives the constant ray). So v_s = Σ_T λ_{s,T} w_T with λ ≥ 0. Define
R'(u)(s,T) := λ_{s,T} e^{[u∈T]} and Φ(s,T) := s. Then R' is ε0-DP, Φ∘R' = R on U, and Φ does not depend on the input.

*Proof of the extreme-ray claim.* Take v ∈ K with min_u v_u = m > 0. If some coordinate lies strictly between m and e·m, then v ± δ·(that coordinate's unit vector) both stay in K for small δ, so v is not extreme. Otherwise every coordinate is m or e·m, so v = m·w_T. ∎

## Step 2 — A four-component decomposition with a guaranteed M-blanket

Lemma B. Let R be ε0-DP on U ⊇ {a, b, c_2, …, c_n} with finite range. Then there exist p ∈ [0, 1/(e+1)], r = 1 − (e+1)p, and
distributions Q^0, Q^1, M, L_2, …, L_n on the refined range such that (after the refinement of Lemma A)

- R'(a) = e p Q^0 + p Q^1 + r M,
- R'(b) = p Q^0 + e p Q^1 + r M,
- R'(c_i) = p Q^0 + p Q^1 + e^{−1} r M + (1 − 2p − e^{−1} r) L_i for every i ≥ 2.

*Proof.* Split the refined outputs (s, T) into D0 = {a ∈ T, b ∉ T}, D1 = {b ∈ T, a ∉ T} and C = the rest. Set p := Σ_{D0} λ and p' := Σ_{D1} λ.
Then R'(a) puts mass e·p on D0, p' on D1 and r on C, and R'(b) puts p, e·p' and the same r on them, because on C we have e^{[a∈T]} = e^{[b∈T]}. Both total 1, so e·p + p' = p + e·p', which gives p = p'.
Let Q^0 := λ|_{D0}/p, Q^1 := λ|_{D1}/p and M := R'(a)|_C / r. That gives the first two lines.
For c_i: on D0 ∪ D1, R'(c_i)(s,T) = λ_{s,T} e^{[c_i∈T]} ≥ λ_{s,T}, which is the mass of pQ^0 + pQ^1. On C, R'(c_i)(s,T) ≥ λ_{s,T} ≥ e^{−1}·R'(a)(s,T) = e^{−1}·r·M(s,T).
The supports are disjoint, so R'(c_i) − pQ^0 − pQ^1 − e^{−1}rM ≥ 0. Its total mass is 1 − 2p − e^{−1}r ≥ 0; normalising it gives L_i. If that mass is 0, take L_i arbitrary. ∎

(The errata's eqn (9) with q ≥ e^{−ε0}(1 − p − e^{ε0}p) is this statement; the errata asserts it, and the proof is included here for completeness.)
Here the *same* weight q = e^{−1}r is used for every i ≥ 2 by moving any excess into L_i. This choice matters for Step 3.

## Step 3 — The adaptive shuffle is a garbling of the label game

**Label game G(n, ε0, policy).** n users: user 1 holds b, users 2..n are "others". At step t a policy chooses p_t ∈ [0, 1/(e+1)] as a function of the past labels
and of auxiliary randomness that is independent of b and revealed to the observer. A uniformly random not-yet-used user then emits a label in {D0, D1, M, L}:
user 1 emits (D0, D1, M, L) with probabilities (e p_t, p_t, r_t, 0) if b = 0 and (p_t, e p_t, r_t, 0) if b = 1, where r_t = 1 − (e+1)p_t. Others emit (p_t, p_t, r_t/e, 1 − 2p_t − r_t/e). The observer sees the label sequence.

Lemma C. For finite output spaces and any adaptive sequence of ε0-DP randomizers, A_s(X_b) = f(G_b(policy)) for some policy and some b-independent kernel f.

*Proof.* Pre-sample, independently of everything else, a uniform ordering σ of {2..n} and uniform seeds ξ_t. Process the labels sequentially. At step t, given z_{<t}, refine R^{(t)}(z_{<t}, ·) on
U = {a, b, c_2..c_n} by Lemma A and decompose it by Lemma B. This gives p_t (a function of z_{<t}, hence of the past labels, σ and ξ) and the components.
If ℓ_t = D0, D1 or M, draw z_t from Q^{0,(t)}, Q^{1,(t)} or M^{(t)} with seed ξ_t. If ℓ_t = L, give the step the identity j = the next unused entry of σ, draw from L_j^{(t)}, and push the result through Φ.
Correctness: (i) Conditional on the hidden assignment of users to steps, the label at step t followed by the component draw has law R'^{(t)}(z_{<t}, x_{π(t)}), by Lemma B. Applying Φ gives R^{(t)}.
(ii) The policy treats all unidentified others symmetrically, and every other has the same label law at every step (this is where the common q is needed). So conditional on the history and on ℓ_t = L, the acting user is uniform over the others not yet identified, for both b.
Assigning identities via σ therefore reproduces the true joint law. User 1 never emits L, so the errata's problem (deciding whether user 1 is in K) does not arise. ∎

## Step 4 — Only two moves matter

Lemma D. For each γ, sup over policies of H_γ(G_0‖G_1) is attained by deterministic policies with p_t ∈ {0, 1/(e+1)}.
*Proof.* Conditioning on the revealed independent randomness turns H_γ into an average over deterministic policies, so fix one. With the other nodes fixed, the joint label law under each b is affine in the parameter p_h at a single history node h.
H_γ is jointly convex in (μ_0, μ_1), so it is convex in p_h and its maximum is at an endpoint. Iterate over the finitely many nodes. ∎

The two moves are:
- **T** (p = 1/(e+1)): user 1 emits D_b w.p. e/(e+1) and D_{1−b} w.p. 1/(e+1); others emit D0 and D1 w.p. 1/(e+1) each and L w.p. (e−1)/(e+1).
- **F** (p = 0): user 1 emits M; others emit M w.p. 1/e and L w.p. 1 − 1/e. This is a pure "location probe" with no direct information about b.

The all-T policy gives exactly the target pair P(ε0): the counts (n_0, n_1) are sufficient. This is also why the errata's class E_{ε0} (every step has p = 1/(e+1)) is covered.

**Conjecture G.** For every n, ε0 and every adaptive policy over {T, F}, G(policy) ≼ G(all-T) = P(ε0).

Theorem (proved here). Conjecture G implies Theorem 3.1 for all adaptive ε0-DP randomizers with finite output spaces (Lemmas A–D and data processing).

## What blocks a proof of G (evidence for the errata's difficulty)

- An F step cannot be obtained from a T step by relabelling each label. T's others produce "D" (the only labels user 1 can produce) w.p. 2/(e+1) > 1/e, so F is a sharper location probe than T. This is the errata's obstruction in a clean form.
- An inductive exchange argument with *arbitrary* state weights (the generalised inequality "F then all-T(k) ≼ all-T(k+1)" for unnormalised mixtures α_b·(user 1 still present) + β_b·(user 1 used)) is **false**. [exch.py](src/exch.py.md) found a gap of +0.0276 at ε0 ≈ 1.60, k = 2 with very unbalanced weights. A proof by induction must restrict to reachable weights.
- Replacing F by an oracle probe (it reveals exactly whether the acting user is user 1) is too strong. With one oracle probe at step 1, H_γ = ((n−1)/n)·H_γ(P^{(n−1)}) for γ ≥ 1, and this exceeds H_γ(P^{(n)}) at ε0 = 1, γ = e^{0.5}, n = 5: 0.08991 > 0.08328 (and at n = 20 and n = 60 as well). So the factor e in F (user 1 vs. others) matters, and any proof must use it.

## Not covered

Infinite output spaces (Lemma A needs a measurable version of the extreme-ray decomposition) are not treated here. This reduction alone leaves Conjecture G open. The later argument is in [proof.md](proof.md).
