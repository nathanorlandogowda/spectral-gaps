# A complementation duality for maximum spectral gaps of graphs (v1.2)

**Brooks, Linz and Lu, *Maximum spectral gaps of graphs*, Linear Algebra Appl. 730 (2026) 297–312,
doi:[10.1016/j.laa.2025.10.024](https://doi.org/10.1016/j.laa.2025.10.024), defined s_{i,j} and made three conjectures.
We prove a duality s_{i,j} = s_{j+1,i−1} and show that all three conjectured values are strict lower bounds.**

Author: Nathan Orlando Gowda (Universitas Padjadjaran). Zenodo (all versions): [doi:10.5281/zenodo.24868755](https://doi.org/10.5281/zenodo.24868755); v1.0: doi:10.5281/zenodo.24868756.
Paper: [paper/gowda_spectral_gaps.pdf](paper/gowda_spectral_gaps.pdf). **v1.2** fixes the table caption and adds exact isolating intervals for Prop. 12 (v1.1 added the duality theorem, the relaxation remark and `lean/C75Dual.lean`; the v1.0 results are unchanged).

## Results

For fixed i, j ≥ 0 let s_{i,j} = lim_{n→∞} max_G (λ_{i+1}(G) − λ_{n−j}(G))/n.

| Statement | Status |
|---|---|
| s_{i,j} = lim (1/2n) max over symmetric ±1 matrices B of (λ_i(B) − λ_{n−j}(B)), i ≥ 1 | PROVEN (Weyl interlacing + "doubling" of a graph; doubling identities Lean-checked) |
| **Duality** s_{i,j} = s_{j+1,i−1}, i ≥ 1, j ≥ 0 | PROVEN |
| α_{i,j} = s_{i−1,j−2} (i,j ≥ 2), β_{i,j} = −s_{j,i−1} (i,j ≥ 1) (Agarwal et al.) | PROVEN |
| s_{1,j} = s_{j+1,0} > (j+2)/(2j+3) for every j ≥ 1 (so Conjectures 1 and 2 are one conjecture, both false) | PROVEN (sign conditions Lean-checked) |
| s_{0,j} ≥ (4j+8)/(4j+7) > Conjecture 3 value, j ≥ 1 (already implied by Agarwal et al.); s_{0,1} ≥ 1.0926142…, s_{0,2} ≥ 1.0668645 | PROVEN / COMPUTED, exact |
| certified lower bounds for further parameters | COMPUTED, exact |
| s_{1,1} = 0.6107681352…, the largest root of 624x⁶+1424x⁵+892x⁴−1056x³−473x²+176x+32 | CONJECTURED |
| s_{0,1} = 1.0926142273…, the largest root of 432x³−540x²+45x+32 | CONJECTURED |
| convex relaxation Φ tight at G_1 but with global value ≈ 0.6110458 > 0.6107681 | COMPUTED (double precision) |

**Proof idea.** One explicit five-class family G_j of weighted looped graphs (two looped classes, two cliques
K_{j+1} joined by a perfect matching, one extra class) is blown up to n vertices. An equitable partition reduces
its spectrum to a 5×5 quotient matrix plus j copies of a 2×2 sum-zero block, and the same holds for the complement.
With rational weights in j, every needed inequality becomes a polynomial in u = j − 1 whose coefficients all have
the same sign, so it holds for all j at once.

## Files

| File | What it is |
|---|---|
| `paper/gowda_spectral_gaps.pdf` (`.tex`) | the paper: statements, full proofs, the table of certified bounds, conjectures, verification |
| `lean/C75Spec.lean` | **Lean 4.36 + Mathlib, 38 theorems.** These cover the quotient determinant identities, every sign condition for all j (as j = s² + 1), root existence via the intermediate value theorem (`thmA`, `thmB`, `thmC`) and the three gap inequalities, plus the 2×2 blocks. `#print axioms` reports only propext, Classical.choice and Quot.sound. Not formalised: the equitable-partition decomposition and the blow-up/limit lemmas, which are proved by hand in the paper. |
| `lean/C75Dual.lean`, `C75DualMut.lean`, `lean_dual_run.txt`, `lean_dual_mutant.txt` | Lean 4 proofs of the doubling identities (the interlacing step is by hand); the mutant fails |
| `code/dual_check.py` | numerical test of all inequalities in the duality proof (29,811 index pairs, 3000 random graphs) |
| `code/relaxw.py`, `data/relaxw_*.npz` | search for the convex relaxation value (hunt data) |
| `lean/C75Mutant.lean`, `lean_mutant_run.txt` | mutation control (a changed weight): fails in 6 places |
| `lean/lean_run.txt`, `lean_axioms_run.txt`, `lean_axioms_run2.txt` | Lean output: 0 errors; axioms of all main theorems |
| `code/gen_lean.py`, `code/lean_tail.lean` | generator of `C75Spec.lean` |
| `code/proof_C.py`, `proof_C2.py`, `proof_alpha.py` | symbolic (SymPy) proofs for all j: Theorems A, B and the Nordhaus–Gaddum result |
| `code/verify2.py` | independent check: full (2j+5)×(2j+5) matrices, no quotient, no SymPy |
| `code/family.py`, `kkt_cont.py`, `kkt_jump.py` | the family G_j and its numerically optimal weights |
| `code/search2.py`, `search_alpha.py`, `frac_test.py` | local searches over weighted looped graphs (and fractional densities) |
| `code/cert_table.py`, `cert_family.py` | exact certificates for the table of 16 bounds |
| `code/exact11.py`, `exact11b.py`, `exact20.py`, `s01exact.py`, `fam0b.py` | the conjectured exact values (sextic, cubic) |
| `code/audit.py`, `data_paper.py` | recompute every number printed in the paper |
| `data/*.json`, `data/val11.txt` | certificates and search optima |

## Reproduce

```
cd code
python -I proof_C.py
python -I proof_C2.py
python -I proof_alpha.py
python -I verify2.py
python -I cert_table.py
```
Needs Python 3 with sympy and mpmath. `python -I code/audit.py` (from the repository root) recomputes every number
printed in the paper from `data/` and ends with ALL CHECKS PASSED. The certificate generators (`cert_table.py`,
`cert_family.py`) read and write JSON in the current folder: run them from `data/`.
Lean: place `lean/C75Spec.lean` in a Lean 4.36 project with Mathlib and run `lake env lean C75Spec.lean`.

## Licence and disclosure
Code: MIT. Text, data, paper: CC BY 4.0. Computations and drafting were assisted by an AI system; all results
were checked as described above.
