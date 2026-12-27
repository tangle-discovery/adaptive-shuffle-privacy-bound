---
kind: evidence
title: Proof of FMT Theorem 3.1 (arXiv:2208.04591v1) for arbitrary adaptive ε0-DP local randomizers
---

# Proof that the original Theorem 3.1 holds for all adaptive ε0-DP local randomizers

Throughout, ε0 > 0, e := e^{ε0} > 1, n ≥ 1, and H_γ(P‖Q) := sup_E [P(E) − γ·Q(E)] for γ ≥ 0 (the hockey-stick divergence).
P_b := P_b(ε0, 1/(e+1)) for b ∈ {0, 1}, as defined in the statement.

**Theorem.** Let R^{(1)}, …, R^{(n)} be as in Theorem 3.1. Each R^{(t)} is a Markov kernel from S^{(1)}×…×S^{(t−1)}×D to S^{(t)}, and R^{(t)}(z_{<t}, ·) is ε0-DP for every z_{<t}, meaning R^{(t)}(z_{<t}, x)(E) ≤ e·R^{(t)}(z_{<t}, x')(E) for all x, x' and measurable E. Let X_0, X_1 be neighbouring datasets (they differ in one entry).
1. For **arbitrary measurable spaces** S^{(t)} and every γ ≥ 0: H_γ(A_s(X_0)‖A_s(X_1)) ≤ H_γ(P_0‖P_1).
   Consequently, every f-divergence (KL, TV, squared Hellinger, χ², …), every Rényi divergence, the trade-off function, and the (ε, δ)-DP profile of (A_s(X_0), A_s(X_1)) are bounded by those of (P_0, P_1).
2. If every S^{(t)} is a **standard Borel space** (this covers finite, countable, Euclidean and Polish output spaces), then there is a Markov kernel g with g(P_b) = A_s(X_b) for b = 0, 1. Hence D(A_s(X_0)‖A_s(X_1)) ≤ D(P_0‖P_1) for **every** D that satisfies the data processing inequality. This is Theorem 3.1 exactly as published.

The only regularity used beyond Markov kernels is in part 2. That part needs a standard Borel space so that an abstract "D satisfying DPI" can be applied through a kernel. Part 1 is unconditional, and Section 6 explains why.

---

## 0. Reductions and notation

A_s is invariant under permuting the dataset (π is uniform), so without loss of generality X_0 = (a, c_2, …, c_n) and X_1 = (b, c_2, …, c_n). Here a = x_1^0 and b = x_1^1. The values c_i are arbitrary and may coincide with each other or with a or b. Only the n+1 inputs U = {a, b, c_2, …, c_n} matter.

**Symmetry.** For probability measures, H_γ(P‖Q) = 1 − γ + γ·H_{1/γ}(Q‖P) when γ > 0 (take complements of E). Swapping a ↔ b swaps X_0 ↔ X_1. Swapping the two coordinates maps P_0 to P_1 and back (since (A + 1 − Δ, C − A + Δ) is (A' + Δ, C − A' + 1 − Δ) with coordinates exchanged and A' = C − A ~ A).
So it suffices to prove part 1 for γ ≥ 1; γ < 1 then follows from the a ↔ b-swapped instance. For γ = 0 both sides equal 1.

## 1. A decomposition of one ε0-DP randomizer (replaces Corollary 3.4)

**Lemma 1.** Let R be ε0-DP on U with values in a measurable space S. Let μ := Σ_{u∈U} R(u), and let f_u := dR(u)/dμ, chosen so that f_u ≤ e·f_{u'} for all u, u' at every point (possible since the inequality holds μ-a.e.; see Section 6 for the measurable choice). Define pointwise
- x := (f_a − f_b)_+ /(e−1), y := (f_b − f_a)_+ /(e−1), w := (e·min(f_a, f_b) − max(f_a, f_b))/(e−1) ≥ 0.

Then:
- (i) f_a = e·x + y + w and f_b = x + e·y + w;
- (ii) x + y + w/e = max(f_a, f_b)/e ≤ f_{c} for every c ∈ U;
- (iii) ∫x dμ = ∫y dμ =: p ∈ [0, 1/(e+1)], and ∫w dμ = 1 − (e+1)p =: r.

*Proof.* (i) is direct algebra in each of the cases f_a ≥ f_b and f_a < f_b. For example, if f_a ≥ f_b then e·x + w = (e f_a − e f_b + e f_b − f_a)/(e−1) = f_a and x + w = (f_a − f_b + e f_b − f_a)/(e−1) = f_b.
(ii) If f_a ≥ f_b: x + w/e = (e f_a − e f_b + e f_b − f_a)/(e(e−1)) = f_a/e, and symmetrically otherwise. Then max(f_a, f_b)/e ≤ f_c by ε0-DP. w ≥ 0 also follows from ε0-DP.
(iii) Integrating (i) gives e∫x + ∫y + ∫w = 1 = ∫x + e∫y + ∫w, so ∫x = ∫y = p, and (e+1)p = 1 − ∫w ≤ 1. ∎

Write Q^0 := x·μ/p, Q^1 := y·μ/p (arbitrary if p = 0), M := w·μ/r (arbitrary if r = 0), and for each i ≥ 2
L_i := (f_{c_i} − x − y − w/e)·μ /(1 − 2p − r/e) (arbitrary if the mass is 0). Then:

    R(a)   = e p Q^0 + p Q^1 + r M,
    R(b)   = p Q^0 + e p Q^1 + r M,                                  (★)
    R(c_i) = p Q^0 + p Q^1 + (r/e) M + (1 − 2p − r/e) L_i     (i = 2..n).

All users i ≥ 2 put the **same** weight q := r/e on user 1's leftover M. This is the key difference from Corollary 3.4 (q = 0) and from the errata's eqn (9) (where q may differ across users and steps).

## 2. Label representation of the adaptive shuffle (replaces Lemma 3.5 / Algorithm 1)

Apply Lemma 1 at every step t and history z_{<t}. This gives measurable p_t(z_{<t}) and r_t = 1 − (e+1)p_t, and component kernels Q^{0,(t)}, Q^{1,(t)}, M^{(t)}, L_i^{(t)} (Section 6). Labels take values in Λ := {D0, D1, M, L}. Define label laws:

- user 1 with b = 0: u^0_p = (e p, p, r, 0); with b = 1: u^1_p = (p, e p, r, 0);
- every other user: o_p = (p, p, r/e, 1 − 2p − r/e).

**Simulated process Sim_b.** Draw σ, a uniformly random ordering of {2, …, n}, and J ~ Unif[n], independently. For t = 1..n:
1. compute p_t = p_t(z_{<t});
2. draw ℓ_t ~ u^b_{p_t} if t = J, else ℓ_t ~ o_{p_t};
3. draw z_t ~ Q^{0,(t)}(z_{<t}), Q^{1,(t)}(z_{<t}) or M^{(t)}(z_{<t}) if ℓ_t = D0, D1 or M. If ℓ_t = L and this is the k-th L so far, draw z_t ~ L^{(t)}_{σ(k)}(z_{<t}).

The kernels define a joint law of (σ, J, ℓ_{1:n}, z_{1:n}). In the divergence comparisons below Sim_b denotes its marginal on (σ, ℓ_{1:n}, z_{1:n}), with J hidden as in Lemma 3.

**Lemma 2.** The z-marginal of Sim_b equals A_s(X_b).

*Proof.* In A_s(X_b), user 1 is at step J = π^{−1}(1) ~ Unif[n]. Given J, the others occupy the remaining steps through a uniform bijection β (from steps other than J onto {2..n}). By (★), conditional on (J, β, z_{<t}), the step-t output law R^{(t)}(z_{<t}, x_{π(t)}) equals the mixture obtained by drawing a label from u^b_{p_t} (if t = J) or o_{p_t} (otherwise) and then drawing from the corresponding component, with L ↦ L^{(t)}_{β(t)}.
So A_s(X_b) is the z-marginal of a process that differs from Sim_b only in using β(t) instead of σ(k) at L-steps. In that process, the label laws o_p do not depend on the identity of the other user, and the components Q^0, Q^1, M are shared. So conditional on everything generated before step t (including identities at earlier L-steps) and on ℓ_t = L, β(t) is uniform over the others not yet revealed at an earlier L-step. This holds because the likelihood of the past depends on β only through the revealed values.
This is exactly the conditional law of σ(k) given the past in Sim_b. By induction over t, the two processes have the same law of (J, ℓ, revealed identities, z). User 1 never emits L, so whether "1 ∈ K" never has to be decided. ∎

**Lemma 3 (likelihood-ratio form).** Let O be the law of the same process in which **every** step draws its label from o_{p_t} (J is irrelevant; if an n-th L occurs, use any fixed identity). Let ρ^b_p(ℓ) := u^b_p(ℓ)/o_p(ℓ), which is well defined because u^b_p ≪ o_p. Then
ρ^0_p(D0) = e, ρ^0_p(D1) = 1, ρ^b_p(M) = e, ρ^b_p(L) = 0, and ρ^1 swaps the D0/D1 values.
The (σ, ℓ, z)-marginal of Sim_b has density Λ_b := (1/n) Σ_{t=1}^n ρ^b_{p_t}(ℓ_t) with respect to O.

*Proof.* Conditional on J = j, Sim_b and O use the same kernels at every step except the label kernel at step j. Its density there is ρ^b_{p_j}(ℓ_j) (chain rule for densities of Ionescu-Tulcea measures). Average over j. The values of ρ follow from the definitions: e p/p = e, p/p = 1, r/(r/e) = e. ∎

## 3. The key comparison: T-increments dominate every step in convex order (new; no analogue in the original proof)

Fix γ ∈ [1, e]. Define the increment v(ℓ) := ρ^0(ℓ) − γρ^1(ℓ), which does not depend on p: v(D0) = e − γ, v(D1) = 1 − γe, v(M) = e(1 − γ), v(L) = 0. Then
H_γ(Sim_0‖Sim_1) = E_O[(Λ_0 − γΛ_1)_+] = (1/n)·E_O[(Σ_t V_t)_+], where V_t := v(ℓ_t).
Under O, conditional on the past F_{t−1} = σ(σ, ℓ_{<t}, z_{<t}), the law of V_t is the law of v(ℓ) for ℓ ~ o_{p_t}. Call this law 𝒱_{p_t}.

**Lemma 4.** For every p ∈ [0, 1/(e+1)], 𝒱_p ≤_cx 𝒱_T, where 𝒱_T := 𝒱_{1/(e+1)} puts mass 1/(e+1) at e−γ, 1/(e+1) at 1−γe and (e−1)/(e+1) at 0. That is, E φ(V) ≤ E φ(V_T) for every convex φ.

*Proof.* Let λ := (e+1)p ∈ [0, 1]. Then o_p = λ·o_{1/(e+1)} + (1−λ)·o_0, where o_0 = (0, 0, 1/e, 1 − 1/e). So 𝒱_p = λ𝒱_T + (1−λ)𝒱_F, where 𝒱_F puts mass 1/e at α := e(1−γ) and 1 − 1/e at 0.
Both means equal 1 − γ. If γ = 1, 𝒱_F = δ_0, and Jensen's inequality gives 𝒱_F ≤_cx 𝒱_T. If γ ∈ (1, e], 𝒱_F is supported on the endpoints of [α, 0]. The support of 𝒱_T, {1 − γe, 0, e − γ}, avoids (α, 0), because 1 − γe ≤ e − eγ = α and e − γ ≥ 0.
Let h be the chord of φ through (α, φ(α)) and (0, φ(0)). Convexity gives φ ≥ h outside (α, 0), so E φ(V_T) ≥ E h(V_T) = h(1−γ) = E h(V_F) = E φ(V_F). Mixing gives E φ(V_p) = λEφ(V_T) + (1−λ)Eφ(V_F) ≤ Eφ(V_T). ∎

**Lemma 5 (adaptive comparison).** Let g_k(s) := E[(s + Σ_{i=1}^k V_T^{(i)})_+] with V_T^{(i)} i.i.d. ~ 𝒱_T. Then E_O[(Σ_{t=1}^n V_t)_+] ≤ g_n(0).

*Proof.* Each g_k is convex, since it is an expectation of convex functions of s, and g_{k+1}(s) = E g_k(s + V_T). Let S_t := Σ_{i≤t} V_i. We show by backward induction that E_O[(S_n)_+ | F_t] ≤ g_{n−t}(S_t) a.s.
For t = n this is equality. Assuming it for t+1:
E[(S_n)_+ | F_t] ≤ E[g_{n−t−1}(S_t + V_{t+1}) | F_t] = ∫ g_{n−t−1}(S_t + v) 𝒱_{p_{t+1}}(dv) ≤ ∫ g_{n−t−1}(S_t + v) 𝒱_T(dv) = g_{n−t}(S_t).
The last inequality is Lemma 4 applied to the convex function v ↦ g_{n−t−1}(S_t + v). Taking t = 0 gives the claim. ∎

**Lemma 6 (the target).** H_γ(P_0‖P_1) = (1/n)·g_n(0).

*Proof.* P_b is the law of the counts (n_0, n_1) of D0 and D1 labels in the process where every step has p = 1/(e+1) (user 1 uses u^b, the others o). Apply Lemma 3 to that process (σ and z are absent). Λ_0 − γΛ_1 = (1/n)·Σ_t v(ℓ_t) depends on ℓ only through (n_0, n_1), so H_γ of the label sequences equals H_γ of the counts. Under O the increments are i.i.d. 𝒱_T. ∎
(Checked numerically by enumeration for n in {1, 2, 5, 12}: [verify_proof.py](src/verify_proof.py.md), check (1).)

## 4. Proof of part 1

Let γ ∈ [1, e]. The z-marginal is a post-processing of (σ, ℓ, z), so Lemma 2 and the data processing inequality for H_γ give H_γ(A_s(X_0)‖A_s(X_1)) ≤ H_γ(Sim_0‖Sim_1). By Lemmas 3, 5 and 6 this is ≤ (1/n)g_n(0) = H_γ(P_0‖P_1).
For γ > e every v(ℓ) ≤ 0, so the same chain gives H_γ(A_s(X_0)‖A_s(X_1)) ≤ 0 ≤ H_γ(P_0‖P_1). The case γ < 1 follows by the symmetry of Section 0.

**Consequences on arbitrary spaces.** Both pairs are mutually absolutely continuous with likelihood ratio in [1/e, e] (Lemma 3 gives Λ_0/Λ_1 ∈ [1/e, e], and likewise for the target). The inequality H_γ(P‖Q) = E_Q[(dP/dQ − γ)_+] for all γ ≥ 0, together with equal means E_Q[dP/dQ] = 1, is the convex-order criterion. So E_{A_1}[f(dA_0/dA_1)] ≤ E_{P_1}[f(dP_0/dP_1)] for every convex f.
This covers all f-divergences and the Rényi divergences (monotone functions of the f-divergence with f(t) = t^α). The trade-off function T(P, Q)(α) = 1 − inf_{γ≥0}[γα + H_γ(Q‖P)] (Neyman–Pearson/Lagrange duality) and the (ε, δ) profile δ(ε) = H_{e^ε} are also monotone in the H_γ curve. ∎

## 5. Proof of part 2 (every D with the data processing inequality)

By part 1 (both orders of the pair, all γ), the trade-off functions satisfy T(P_0, P_1) ≤ T(A_s(X_0), A_s(X_1)) pointwise.
**Blackwell's theorem**, as stated in Dong, Roth and Su, "Gaussian Differential Privacy", J. R. Stat. Soc. B 84(1), 2022, Proposition 2.10 (originally Blackwell, Ann. Math. Statist. 24, 1953), says: T(P, Q) ≤ T(P', Q') if and only if there is a randomized algorithm (Markov kernel) Proc with Proc(P) = P' and Proc(Q) = Q'.
Apply it with (P, Q) = (P_0, P_1) on the finite set {0..n}² and (P', Q') = (A_s(X_0), A_s(X_1)) on the standard Borel space ΠS^{(t)} (where such kernels exist). Then D(A_s(X_0)‖A_s(X_1)) = D(Proc(P_0)‖Proc(P_1)) ≤ D(P_0‖P_1) for any D that satisfies DPI. ∎

## 6. Measurability, and why it loses no generality

- **Jointly measurable densities.** If each S^{(t)} is countably generated by an algebra {B_1, B_2, …}, let 𝒫_m be the finite partition generated by B_1..B_m, and κ_u := R^{(t)}(·, u), ν := Σ_u κ_u. Then f_u^{(m)}(z_{<t}, s) := Σ_{A∈𝒫_m} 1_A(s)·κ_u(z_{<t}, A)/ν(z_{<t}, A) (0/0 := 0) is jointly measurable.
  For each fixed z_{<t} it is a ν(z_{<t}, ·)-martingale in m with limit dκ_u/dν (Doob's martingale convergence theorem). So f_u := limsup_m f_u^{(m)} is a jointly measurable version of the density.
  The ε0-DP inequalities hold for every f_u^{(m)} (they are ratios of masses of the same set), hence for f_u everywhere. So p_t(z_{<t}) = ∫(f_a − f_b)_+ dν/(e−1) and all the component kernels in (★) are measurable.
- **Arbitrary measurable spaces (part 1).** Fix an event E in ⊗_t S^{(t)}. E lies in ⊗_t G_t for countably generated sub-σ-algebras G_t ⊆ S^{(t)} (the class of such sets is a σ-algebra that contains the rectangles).
  Enlarge the G_t backwards for t = n, …, 2: for each set B in a countable generating algebra of G_t and each u ∈ U, z_{<t} ↦ R^{(t)}(z_{<t}, u)(B) is measurable with respect to countably many sets of ⊗_{s<t}S^{(s)}. Add generators for these to the G_s, s < t; this is still countable.
  By Dynkin's π-λ theorem, each R^{(t)}(·, u) restricted to G_t is then a kernel from (Π_{s<t}S^{(s)}, ⊗G_s) to (S^{(t)}, G_t), and it is still ε0-DP. The restriction of A_s(X_b) to ⊗G_t is the shuffle of these restricted kernels (uniqueness in Ionescu-Tulcea).
  The countably generated case therefore gives A_s(X_0)(E) − γA_s(X_1)(E) ≤ H_γ(P_0‖P_1) for every E, which is part 1 in full generality.
- **Standard Borel (part 2)** is used only to turn hockey-stick dominance into a kernel, so that an *arbitrary* DPI-satisfying D can be applied. Every divergence used in DP accounting (hockey-stick/(ε, δ), trade-off/f-DP, f-divergences, Rényi) is covered by part 1 with no assumption.
- Pure DP (δ = 0) is used exactly once: Lemma 1(ii), max(f_a, f_b) ≤ e·f_c pointwise, and w ≥ 0.

## 7. Where this departs from the original proof of Lemma 3.5, and why the errata's objection does not apply

1. **Decomposition (Lemma 1 vs. Corollary 3.4).** The original gives users i ≥ 2 only p Q^0 + p Q^1 plus their own leftover. User 1's leftover Q_1 (here M) is then a component that only user 1 emits.
   Here every other user emits user 1's leftover M with the common weight r/e, which ε0-DP guarantees by Lemma 1(ii). A step that outputs from M needs no identity, so the only steps that need identities are L-steps, and user 1 never produces L. The set K of the original proof (identity-needing users) therefore never contains user 1. The question "is 1 ∈ K?", whose answer depends on (n_0, n_1) and hence on b, never arises.
   This is the fix the errata's Lemma 7.3 uses. The errata could not combine it with a single target because the parameters (p, q) vary across randomizers and steps.
2. **No post-processing to a fixed P(ε0, p\*).** The original maps every step to a common p\* with the kernel g(·, p). Here the per-step parameter p_t(z_{<t}) is allowed to vary adaptively, and the comparison with P_b(ε0, 1/(e+1)) is not a step-by-step garbling (no such garbling exists: an M-step is a sharper "location probe" than a clone step, since 1/e < 2/(e+1)).
   Instead the comparison is made on the **likelihood-ratio increments**. Every step contributes an increment whose law is dominated in convex order by the increment of a p = 1/(e+1) step (Lemma 4). The two laws have the same mean, and the larger law puts no mass strictly inside the support interval of the smaller.
   Backward induction then handles adaptivity (Lemma 5). This replaces Lemma 3.5's explicit post-processing f.
3. **From hockey-stick to all DPI divergences.** The original obtained D(·‖·) directly from the explicit f. Here it comes from Blackwell's theorem (part 2) or from convex order (part 1).

## 8. Checks performed (evidence, not part of the proof)

[verify_proof.py](src/verify_proof.py.md):
- (1) the identity of Lemma 6 by floating-point enumeration (n in {1, 2, 5, 12}, 4 values of ε0, 4 values of γ);
- (2) Lemma 4's convex order on a dense grid;
- (3) Lemma 1's pointwise identities on 20,000 random ε0-DP density vectors.

All passed. Independent of the proof, floating-point local searches over the full adaptive randomizer space ([numerics.md](numerics.md)) found no violation for n ≤ 4, and the bound is attained with equality at many (ε0, γ).
