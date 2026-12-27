---
kind: evidence
title: Numerical search for a counterexample to FMT Theorem 3.1 (none found)
---

# Numerical evidence (float64 search; this is evidence, not a proof)

All scripts are in [src/](src/) as code pages. They were run in the sandbox on 2026-12-14 with Python 3, numpy and scipy 1.17.1 (HiGHS LP).
"gap" means max found H_γ(A_s(X_0)‖A_s(X_1)) − H_γ(P_0(ε0,1/(e+1))‖P_1(ε0,1/(e+1))). A positive gap above float noise (~1e-15) would be a candidate counterexample.
Cases with γ < 1 follow from γ > 1 by swapping a and b, because the search space and the target pair are both symmetric under that swap.

## Method
After Lemma A of [reduction.md](reduction.md), every randomizer restricted to the dataset values is, without loss of generality, a mixture over the extreme rays w_T, T ⊊ U, and each R^{(t)}(z_{<t}, ·) is a point of the polytope {λ ≥ 0 : Σ_T λ_T w_T = 1}.
For fixed γ, the event E and all other steps, the objective A_0(E) − γA_1(E) is linear in each node's λ. We therefore alternate numerical LP solves (one per history node) with the best-event update until no improvement, from random vertex starts.
This is a local search over the **full adaptive** space, not over a restricted family.

## Results (all gaps ≤ float noise; the table includes a single-flip discrepancy of +1.2e-15)

| script | setting | (ε0, γ) grid | restarts | max gap |
|---|---|---|---|---|
| [search2.py](src/search2.py.md) | n=2, adaptive, D={a,b,c} | ε0∈{0.5,1,2,3}, 5 γ each | 40 | +1.1e-16 (bound attained with equality) |
| [search3.py](src/search3.py.md) | n=3, adaptive, x2=x3 and x2≠x3 (4-element domain) | ε0∈{1,2,3}, 3 γ | 20 / 6 | +5.6e-17 |
| s3b.py | n=3, adaptive | ε0∈{0.2,4,6}, γ=e^{fε0}, f∈{.3,.6,.85,.95,.99} | 25 | +1.1e-16 |
| [searchn.py](src/searchn.py.md) | n=4, adaptive, x2=x3=x4 | ε0∈{1,3,5}, f∈{.2,.5,.8,.95} | 8 | 0 |
| snX.py | n=3 with x2 ∈ {a,b}: (a,a,c)/(b,a,c), (a,b,c)/(b,b,c) | ε0∈{2,4} | 10 | +8.3e-17 |
| [iid.py](src/iid.py.md)+iidsearch.py | non-adaptive identical R, n ≤ 6, Nelder–Mead over the polytope | ε0∈{0.5,1,2,3,4} | 60 | −5e-07 (negative) |
| [labelgame.py](src/labelgame.py.md) | Conjecture G (label game, adaptive T/F policies), n=2..5 | ε0∈{0.5,1,2,3,5}, f∈{0,.3,.6,.85,.97} | 6 coordinate-ascent restarts | +2.2e-16 |
| [lgflip.py](src/lgflip.py.md) | all-T policy vs every single-node flip to F, n=4,5 | ε0∈{0.3,1,2,3,5}, 7 γ | exhaustive single flips | +1.2e-15 (float noise) |
| [pq.py](src/pq.py.md) | fixed-p game P(ε0,p,q=e^{−ε0}(1−(e+1)p)) vs target | n∈{2,3,5,10,20}, ε0∈{0.5..5}, 9 p, 5 γ | grid | +1.1e-16 |

Observation: for many (ε0, γ) with γ ≥ e^{ε0/2}, the adaptive search attains the target value **exactly**, so the bound is tight there. For small γ it stays strictly below.

## What this does not show
- The searches are local and in floating point. They cannot rule out a violation at larger n, in other (ε0, γ), or in regions the search did not reach.
- No violation was found, so there is no counterexample to state in exact arithmetic.

## Rerun
`cd src && python3 search2.py 1` (about 1 min), `python3 search3.py 2 3 20`, `python3 searchn.py 11 4 3 8`, `python3 labelgame.py 4 2`, `python3 lgflip.py 5`, `python3 pq.py`, `python3 exch.py`.
