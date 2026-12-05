"""Exact certificates for the best-known lower bounds table.
For each (A, x): integer part sizes q = round(x * 10^7) (graph on n = sum q vertices, blow-up with unequal parts);
the nonzero eigenvalues of the blow-up = eigenvalues of A diag(q). Exact characteristic polynomial (Berkowitz over
Fractions), Sturm counts with multiplicity (verify2.roots_count_mult). Certify:
  s-type (i,j): #eig >= T1 is >= i+1 and #eig <= T2 is >= j+1  (zeros of the blow-up added if T1 <= 0 <= ... not used)
  alpha-type (i,j): #eig(A diag q) >= T1 is >= i, #eig((J-A) diag q) >= T2 is >= j
  bound = (T1 - T2)/n (s-type) or (T1 + T2)/n (alpha). T1, T2 rationals just inside the numeric eigenvalues.
Then the looped graph with these part sizes gives spread >= bound * n, and its t-blowups give s >= bound (BLL Lemma 1, 3)."""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
import numpy as np
from verify2 import berkowitz, roots_count_mult

def cert(A, x, i, j, kind):
    A = np.array(A, int); x = np.array(x, float)
    keep = x > 1e-9; A = A[np.ix_(keep, keep)]; x = x[keep]
    q = [max(1, int(round(v * 10**7))) for v in x]; n = sum(q)
    s = np.sqrt(np.array(q, float))
    def num_eigs(M): return np.sort(np.linalg.eigvalsh(M * np.outer(s, s)))[::-1]
    def exact_poly(M): return berkowitz([[F(int(M[r][c])) * q[c] for c in range(len(q))] for r in range(len(q))])
    big = F(10 * n)
    if kind == "s":
        ev = num_eigs(A); evp = np.sort(np.concatenate([ev, np.zeros(i + j + 2)]))[::-1]
        t1, t2 = evp[i], evp[::-1][j]
        T1 = F(t1 - 1e-6 * n).limit_denominator(10**6); T2 = F(t2 + 1e-6 * n).limit_denominator(10**6)
        p = exact_poly(A)
        c1 = roots_count_mult(p, T1, big) if T1 > 0 else None
        c2 = roots_count_mult(p, -big, T2) if T2 < 0 else None
        ok = (c1 is not None and c1 >= i + 1) and (c2 is not None and c2 >= j + 1)
        return ok, (T1 - T2) / n, n, (c1, c2)
    else:
        ev1 = num_eigs(A); ev2 = num_eigs(1 - A)
        T1 = F(ev1[i - 1] - 1e-6 * n).limit_denominator(10**6); T2 = F(ev2[j - 1] - 1e-6 * n).limit_denominator(10**6)
        p1 = exact_poly(A); p2 = exact_poly(1 - A)
        c1 = roots_count_mult(p1, T1, big); c2 = roots_count_mult(p2, T2, big)
        ok = c1 >= i and c2 >= j and T1 > 0 and T2 > 0
        return ok, (T1 + T2) / n, n, (c1, c2)

if __name__ == "__main__":
    best = {}
    for f in glob.glob("s2best_*.json") + glob.glob("best_seed*.json"):
        d = json.load(open(f))
        items = d.items() if "val" not in d else [(os.path.basename(f).split("_")[1], d)]
        for key, v in items:
            ij = key.replace(",", "")
            if len(ij) != 2: continue
            i, j = int(ij[0]), int(ij[1])
            if (("s", i, j) not in best) or v["val"] > best[("s", i, j)][0]: best[("s", i, j)] = (v["val"], v, f)
    for f in glob.glob("alpha_*.json"):
        d = json.load(open(f)); ij = os.path.basename(f).split("_")[1]; i, j = int(ij[0]), int(ij[1])
        if (("a", i, j) not in best) or d["val"] > best[("a", i, j)][0]: best[("a", i, j)] = (d["val"], d, f)
    out = {}
    for key in sorted(best):
        val, v, f = best[key]; kind, i, j = key
        ok, lb, n, cnt = cert(v["A"], v["x"], i, j, kind)
        print(f"{kind}_({i},{j}) numeric {val:.9f}  certified >= {float(lb):.9f}  n={n}  counts={cnt}  {'OK' if ok else 'FAIL'}  [{f}]", flush=True)
        out[f"{kind}_{i}{j}"] = {"numeric": val, "certified_lb": str(lb), "certified_float": float(lb), "n": n, "ok": ok, "src": f,
                                 "A": [list(map(int, r)) for r in v["A"]], "x": v["x"]}
    json.dump(out, open("table_certificates.json", "w"), indent=1)
