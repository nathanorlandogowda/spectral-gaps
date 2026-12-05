"""Independent check of Theorems A and B (no sympy, no quotient/representation theory).
For each j: build the FULL (2j+5)x(2j+5) looped 0/1 matrix M of G_j and the rational part weights w (parametrisation C,
e solved exactly by our own 1-D rational root of a linear equation found by evaluating det at two e values), form
B = M diag(w) (same nonzero spectrum as the weighted blow-up), compute its characteristic polynomial exactly
(Berkowitz algorithm over Fractions), and count real roots in intervals with Sturm sequences:
  Thm A: #roots > tau  >= 2  and  #roots <= -(c+d) >= j+1   (tau = (j+2)/(2j+3) W - (c+d))
  Thm B: complement K = J - M: #roots >= c+d >= j+2 and #roots < -tau' >= 1 (tau' = (j+2)/(2j+3) W' - (c+d)).
usage: python -I verify2.py JMAX"""
import sys
from fractions import Fraction as F

def berkowitz(A):
    """characteristic polynomial det(tI - A), coefficients highest degree first (exact)."""
    n = len(A)
    def mat_vec(M, v): return [sum(M[i][k] * v[k] for k in range(len(v))) for i in range(len(M))]
    C = [F(1)]
    polys = []
    vect = [F(1)]
    # standard Berkowitz: build Toeplitz products
    p = [F(1), -A[0][0]]
    for r in range(1, n):
        R = A[r][:r]; S = [A[i][r] for i in range(r)]; Asub = [row[:r] for row in A[:r]]; arr = A[r][r]
        col = [F(1), -arr]
        v = S[:]
        for k in range(r):
            col.append(-sum(R[i] * v[i] for i in range(r)))
            v = mat_vec(Asub, v)
        # Toeplitz lower-triangular (r+2) x (r+1) times p
        newp = []
        for i in range(r + 2):
            s = F(0)
            for k in range(r + 1):
                if 0 <= i - k < len(col): s += col[i - k] * p[k]
            newp.append(s)
        p = newp
    return p

def peval(p, x):
    s = F(0)
    for c in p: s = s * x + c
    return s

def pdiv_rem(a, b):
    a = a[:]; out = []
    while len(a) >= len(b):
        q = a[0] / b[0]; out.append(q)
        for i in range(len(b)): a[i] -= q * b[i]
        a.pop(0)
    while a and a[0] == 0: a.pop(0)
    return out, a

def strip(p):
    while len(p) > 1 and p[0] == 0: p = p[1:]
    return p

def sturm_count(p, lo, hi):
    """number of distinct real roots in (lo, hi]"""
    p = strip(p); seq = [p, strip([c * (len(p) - 1 - i) for i, c in enumerate(p[:-1])])]
    while len(seq[-1]) > 1 or (len(seq[-1]) == 1 and seq[-1][0] != 0):
        _, r = pdiv_rem(seq[-2], seq[-1])
        if not r: break
        seq.append([-c for c in r])
    def V(x):
        vals = [peval(q, x) for q in seq]; vals = [v for v in vals if v != 0]
        return sum(1 for a, b in zip(vals, vals[1:]) if (a > 0) != (b > 0))
    return V(lo) - V(hi)

def _mult_strip(p, r):
    k = 0; q = strip(p)
    while len(q) > 1 and peval(q, r) == 0:
        q, rem = pdiv_rem(q, [F(1), -r]); k += 1
    return k, q

def roots_count_mult(p, lo, hi):
    """roots with multiplicity in (lo, hi]: strip endpoint roots exactly, count interior, add multiplicity at hi."""
    mh, q = _mult_strip(p, hi); ml, q = _mult_strip(q, lo)
    return mh + _interior(q, lo, hi)

def _interior(p, lo, hi):
    """count roots WITH multiplicity in (lo,hi] by repeatedly dividing out gcd with derivative."""
    tot = 0; q = strip(p)
    while len(q) > 1:
        tot += sturm_count(q, lo, hi)
        d = strip([c * (len(q) - 1 - i) for i, c in enumerate(q[:-1])])
        # q <- gcd(q, q')
        a, b = q, d
        while len(b) > 1 or (len(b) == 1 and b[0] != 0):
            _, r = pdiv_rem(a, b)
            a, b = b, (r if r else [F(0)])
        g = [c / a[0] for c in a]
        if len(g) <= 1: break
        q = g
    return tot

def build(j, a, b, c, d, e):
    names = ['A', 'B'] + [('P', i) for i in range(j + 1)] + [('Q', i) for i in range(j + 1)] + ['e']
    idx = {n: k for k, n in enumerate(names)}; n = len(names)
    M = [[0] * n for _ in range(n)]
    def ed(u, v): M[idx[u]][idx[v]] = M[idx[v]][idx[u]] = 1
    ed('A', 'A'); ed('B', 'B'); ed('e', 'B')
    for i in range(j + 1):
        ed('A', ('P', i)); ed('B', ('Q', i)); ed('e', ('P', i)); ed(('P', i), ('Q', i))
        for l in range(i + 1, j + 1): ed(('P', i), ('P', l)); ed(('Q', i), ('Q', l))
    w = [a, b] + [c] * (j + 1) + [d] * (j + 1) + [e]
    return M, w

def charpoly_weighted(M, w):
    n = len(M); B = [[F(M[i][k]) * w[k] for k in range(n)] for i in range(n)]
    return berkowitz(B)

def solve_e(j, a, b, c, d, target, complement):
    """e making `target` an eigenvalue: det(target I - B(e)) is affine in e? (B(e) has e in one column) -> yes,
    the determinant is affine in e (e appears in exactly one column). Solve from two evaluations."""
    vals = []
    for ee in (F(0), F(1)):
        M, w = build(j, a, b, c, d, ee)
        if complement: M = [[1 - x for x in row] for row in M]
        p = charpoly_weighted(M, w)
        for _ in range(j):                      # divide out the antisymmetric eigenvalue (multiplicity j), exactly
            p, rem = pdiv_rem(p, [F(1), -target])
            assert not rem or all(x == 0 for x in rem), "antisymmetric multiplicity check failed"
        vals.append(peval(p, target))
    # det at e = vals[0] + e * (vals[1]-vals[0])
    return -vals[0] / (vals[1] - vals[0])

def _main():
  JMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10
  for j in range(1, JMAX + 1):
      a = F(1, 4) + F(1, 8 * j + 8); b = F(1, 4) + F(3, 8 * j + 24); c = F(1, 4 * j + 6); d = F(1, 4 * j + 10)
      conj = F(j + 2, 2 * j + 3)
      # Theorem A
      e = solve_e(j, a, b, c, d, -(c + d), False)
      M, w = build(j, a, b, c, d, e); p = charpoly_weighted(M, w); W = sum(w)
      tau = conj * W - (c + d); big = F(10)
      nA_top = roots_count_mult(p, tau, big); nA_bot = roots_count_mult(p, -big, -(c + d))
      okA = e > 0 and nA_top >= 2 and nA_bot >= j + 1
      # Theorem B
      e2 = solve_e(j, a, b, c, d, c + d, True)
      M2, w2 = build(j, a, b, c, d, e2); M2 = [[1 - x for x in row] for row in M2]; p2 = charpoly_weighted(M2, w2); W2 = sum(w2)
      tau2 = conj * W2 - (c + d)
      def mult_at(p, r):
          k = 0; q = strip(p)
          while len(q) > 1 and peval(q, r) == 0:
              q, _ = pdiv_rem(q, [F(1), -r]); k += 1
          return k
      nB_top = roots_count_mult(p2, c + d, big) + mult_at(p2, c + d)
      # strictness: roots strictly below -tau2 (use -tau2 - tiny is fine only if no root at -tau2; check)
      nB_bot_strict = roots_count_mult(p2, -big, -tau2) - (1 if peval(p2, -tau2) == 0 else 0)
      okB = e2 > 0 and nB_top >= j + 2 and nB_bot_strict >= 1
      print(f"j={j:2d} A: e={float(e):.6g} roots>tau {nA_top} (need 2), roots<=-(c+d) {nA_bot} (need {j+1}) {'OK' if okA else 'FAIL'} | "
            f"B: e={float(e2):.6g} roots>=c+d {nB_top} (need {j+2}), roots<-tau {nB_bot_strict} (need 1) {'OK' if okB else 'FAIL'}", flush=True)

if __name__ == "__main__":
    _main()
