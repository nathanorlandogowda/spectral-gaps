# Maximum spectral gaps of graphs: the conjectured values of s_{1,j}, s_{i,0} and s_{0,j} are not attained

**Shows that all three conjectures of W. Brooks, W. Linz and L. Lu, *Spectral gaps of graphs*,
Linear Algebra Appl. 730 (2026) 297–312, doi:[10.1016/j.laa.2025.10.024](https://doi.org/10.1016/j.laa.2025.10.024),
fail for every admissible parameter. The same family also improves the Nordhaus–Gaddum bound of Agarwal et al., arXiv:2607.15941.**

Author: Nathan Orlando Gowda (Universitas Padjadjaran). Zenodo (all versions): [doi:10.5281/zenodo.24868755](https://doi.org/10.5281/zenodo.24868755); v1.0: doi:10.5281/zenodo.24868756.
Note: [paper/gowda_spectral_gaps.pdf](paper/gowda_spectral_gaps.pdf).

## Results

For fixed i, j ≥ 0 let s_{i,j} = lim_{n→∞} max_G (λ_{i+1}(G) − λ_{n−j}(G))/n, where the maximum runs over graphs on n vertices.

| Conjectured value (Brooks–Linz–Lu) | What we prove | Status |
|---|---|---|
| s_{1,j} = (j+2)/(2j+3), j ≥ 1 | s_{1,j} > (j+2)/(2j+3) for **every** j ≥ 1 | PROVEN |
| s_{i,0} = (i+1)/(2i+1), i ≥ 1 | s_{i,0} > (i+1)/(2i+1) for **every** i ≥ 2 (i = 1 is already excluded by their s_{1,0} = 1/√2) | PROVEN |
| s_{0,j} = ((2j+5)+√(4j²+16j+17))/(4(j+2)), j ≥ 1 | s_{0,j} is strictly larger for **every** j ≥ 1 | PROVEN |
| Nordhaus–Gaddum α_{2,j+2} (Agarwal et al.) | α_{2,j+2} > (j+2)/(2j+3) for every j ≥ 1 | PROVEN |
| 16 parameters (i, j) | certified lower bounds (exact characteristic polynomials of explicit graphs) | COMPUTED, exact |
| s_{1,1} = s_{2,0} = α_{2,3} = 0.6107681352…, the largest root of 624x⁶+1424x⁵+892x⁴−1056x³−473x²+176x+32 | best value found by search | CONJECTURED |
| s_{0,1} = 1.0926142273…, the largest root of 432x³−540x²+45x+32 | best value found by search | CONJECTURED |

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
