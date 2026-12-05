"""Audit: recompute every number printed in paper.tex (run: python -I code/audit.py from the repository root).
Exact arithmetic (SymPy rationals / Fractions) wherever a claim is proved; mpmath for printed decimals.
Exit code 0 and 'ALL CHECKS PASSED' only if every check holds."""
import sys, os, json
sys.stdout.reconfigure(encoding='utf-8')
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(os.path.dirname(HERE), "data")
import sympy as sp, mpmath as mp
from fractions import Fraction as F
mp.mp.dps = 60
fails = []
def check(name, cond, info=""):
    print(("OK   " if cond else "FAIL ") + name + (f"  [{info}]" if info else "")); (None if cond else fails.append(name))

j, t, x, h, E = sp.symbols('j t x h E')
R = sp.Rational
conj1 = lambda jj: R(jj + 2, 2 * jj + 3)
conj3 = lambda jj: ((2 * jj + 5) + sp.sqrt(4 * jj**2 + 16 * jj + 17)) / (4 * (jj + 2))

# --- Section 3: weights, e_A, e_B --------------------------------------------------------------------
a = R(1, 4) + 1 / (8 * j + 8); b = R(1, 4) + 3 / (8 * j + 24); c = 1 / (4 * j + 6); d = 1 / (4 * j + 10)
Q = sp.Matrix([[a, 0, (j+1)*c, 0, 0], [0, b, 0, (j+1)*d, E], [a, 0, j*c, d, E], [0, b, c, j*d, 0], [0, b, (j+1)*c, 0, 0]])
detQ = sp.expand((t * sp.eye(5) - Q).det()); check("det(tI-Q_j) divisible by t", sp.expand(detQ.subs(t, 0)) == 0)
r = sp.cancel(detQ / t)
QK = sp.ones(5, 1) * sp.Matrix([[a, b, (j+1)*c, (j+1)*d, E]]) - Q
pK = (t * sp.eye(5) - QK).det()
NA = 64*j**6+832*j**5+4408*j**4+12184*j**3+18514*j**2+14614*j+4647
DA = 64*j**6+928*j**5+5368*j**4+15916*j**3+25618*j**2+21253*j+7086
NB = 16*j**4+112*j**3+274*j**2+282*j+105
DB = 64*j**6+864*j**5+4600*j**4+12420*j**3+18010*j**2+13371*j+4002
eA = 4*(j+2)*NA/((2*j+3)*(2*j+5)**2*DA); eB = 4*(j+2)*NB/((2*j+3)*DB)
check("e_A makes -(c+d) a root of r_j", sp.simplify(r.subs(E, eA).subs(t, -(c+d))) == 0)
check("e_B makes c+d a root of det(tI-Qbar_j)", sp.simplify(pK.subs(E, eB).subs(t, c+d)) == 0)
check("condition affine in e (r)", sp.degree(sp.numer(sp.together(r.subs(t, -(c+d)))), E) == 1)
for nm, P in (("N_A", NA), ("D_A", DA), ("N_B", NB), ("D_B", DB)):
    check(f"{nm} has positive coefficients", all(cf > 0 for cf in sp.Poly(P, j).all_coeffs()))

# antisymmetric blocks of Section 3
cc, dd = sp.symbols('cc dd', positive=True)
check("block [[-c,d],[c,-d]] eigenvalues {0,-(c+d)}", set(sp.Matrix([[-cc, dd], [cc, -dd]]).eigenvals()) == {0, -(cc+dd)})
check("block [[c,-d],[-c,d]] eigenvalues {0,c+d}", set(sp.Matrix([[cc, -dd], [-cc, dd]]).eigenvals()) == {0, cc+dd})

# explicit-weight gaps (Thm A at j = 1: excess 0.0065) and positivity of e
def gapA(jj):
    sub = {j: jj}; ev = eA.subs(sub)
    M = mp.matrix([[mp.mpf(sp.Rational(Q[i, k].subs(E, ev).subs(sub)).p) / sp.Rational(Q[i, k].subs(E, ev).subs(sub)).q for k in range(5)] for i in range(5)])
    eig = sorted([mp.re(z) for z in mp.eig(M)[0]], reverse=True)
    W = sp.Rational((a + b + (j+1)*(c+d) + eA).subs(sub)); cd_ = sp.Rational((c+d).subs(sub))
    return (eig[1] + mp.mpf(cd_.p)/cd_.q) / (mp.mpf(W.p)/W.q)
g1 = gapA(1); check("explicit G_1 excess = 0.0065 (rounded)", round(float(g1 - mp.mpf(3)/5), 4) == 0.0065, mp.nstr(g1, 12))

# --- Prop s0j --------------------------------------------------------------------------------------------
diff = sp.expand((8*j**2+30*j+29)**2 - (4*j**2+16*j+17)*(4*j+7)**2)
check("(8j^2+30j+29)^2-(4j^2+16j+17)(4j+7)^2 = 4j+8", diff == 4*j + 8)
check("(4j+8)/(4j+7)=((2j+5)+...)/... equivalence algebra", sp.simplify((4*j+8)/(4*j+7) - ((2*j+5)+(8*j**2+30*j+29)/(4*j+7))/(4*(j+2))) == 0)
for jj in range(1, 5):
    check(f"(4j+8)/(4j+7) > Conj3 at j={jj}", sp.Rational(4*jj+8, 4*jj+7) > conj3(jj))
check("20/19 printed 1.0526315", mp.floor(mp.mpf(20)/19*10**7) == 10526315)
check("24/23 printed 1.0434782", mp.floor(mp.mpf(24)/23*10**7) == 10434782)
# H = J_{2k-1} v co(k J_2): lambda_1 = 4k-2, -2 with multiplicity k-1 (k = 3)
k = 3; n = 4*k - 1; import numpy as np
Hm = np.ones((n, n));
for p in range(k): i0 = 2*k - 1 + 2*p; Hm[i0, i0] = Hm[i0+1, i0+1] = Hm[i0, i0+1] = Hm[i0+1, i0] = 0
ev = np.sort(np.linalg.eigvalsh(Hm)); check("H (k=3): lambda_1 = 4k-2", abs(ev[-1] - (4*k-2)) < 1e-9)
check("H (k=3): -2 has multiplicity k-1", sum(abs(ev + 2) < 1e-9) == k - 1)

# --- Prop s01 ---------------------------------------------------------------------------------------------
hp = sp.symbols('hp', positive=True); tt = sp.symbols('tt')
Qh = sp.Matrix([[hp, 2, 1/hp], [hp, 1, 0], [hp, 0, 0]])
check("hub quotient charpoly = (t+1)(t^2-(h+2)t+1)", sp.expand((tt*sp.eye(3)-Qh).det() - (tt+1)*(tt**2-(hp+2)*tt+1)) == 0)
V = hp*(hp+4+sp.sqrt(hp**2+4*hp))/(2*(hp+1)**2)
lam = (hp+2+sp.sqrt(hp**2+4*hp))/2
check("V(h) = (lambda_+ + 1)/W", sp.simplify((lam+1)/((hp+1)**2/hp) - V) == 0)
Vh = h*(h+4+sp.sqrt(h**2+4*h))/(2*(h+1)**2)   # unrestricted symbol: keeps sqrt(h^2+4h) as one radical
n_, _ = sp.fraction(sp.together(sp.diff(Vh, h))); n_ = sp.expand(n_); S = sp.sqrt(h**2+4*h)
A0 = n_.subs(S, 0); B0 = sp.expand((n_ - A0)/S)
check("critical polynomial = -4h(h^3-21h+16)", sp.expand(sp.factor(sp.expand(A0**2 - B0**2*(h**2+4*h))) + 4*h*(h**3-21*h+16)) == 0)
hs = max(sp.Poly(h**3-21*h+16).real_roots(), key=lambda z: z.evalf())
mpoly = sp.minimal_polynomial(V.subs(hp, hs), x)
check("V(h*) has minimal polynomial 432x^3-540x^2+45x+32", sp.expand(mpoly - (432*x**3-540*x**2+45*x+32)) == 0)
rho = max(mp.polyroots([432, -540, 45, 32]))
check("rho = 1.09261422732522747...", mp.nstr(rho, 18) == "1.09261422732522747", mp.nstr(rho, 20))
check("rho > 12/11 > (7+sqrt37)/12", rho > mp.mpf(12)/11 > (7+mp.sqrt(37))/12)
check("(7+sqrt37)/12 = conj3(1)", sp.simplify(conj3(1) - (7+sp.sqrt(37))/12) == 0)
check("h* = 4.13940995...", mp.nstr(mp.mpf(str(sp.N(hs, 30))), 9) == "4.13940996")

# --- Section 5: certified table ----------------------------------------------------------------------------
tc = json.load(open(os.path.join(ROOT, "table_certificates.json")))
fc = json.load(open(os.path.join(ROOT, "family_certificates.json")))
fam = {int(kk): (F(v["s1j"][0]), v["s1j"][1], F(v["sj10"][0]), v["sj10"][1], F(v["alpha2j2"][0]), v["alpha2j2"][1]) for kk, v in fc.items()}
def tab(key): v = tc[key]; return F(v["certified_lb"]), v["ok"]
def floor7(q): return F(int(q * 10**7), 10**7)
rows = [  # (name, printed, certified value source, previous, upper)
    ("s_{0,2}", "1.0668645", tab("s_02"), "1.0664", "1.0774"),
    ("s_{1,1}", "0.6107661", (fam[1][0], fam[1][1]), "0.6000", "0.6124"),
    ("s_{1,2}", "0.5761108", tab("s_12"), "0.5714", "0.5774"),
    ("s_{1,3}", "0.5577610", (fam[3][0], fam[3][1]), "0.5556", "0.5590"),
    ("s_{1,4}", "0.5467286", (fam[4][0], fam[4][1]), "0.5455", "0.5477"),
    ("s_{2,0}", "0.6107661", (fam[1][2], fam[1][3]), "0.6000", "0.6123"),
    ("s_{3,0}", "0.5760497", tab("s_30"), "0.5714", "0.5774"),
    ("s_{4,0}", "0.5577610", (fam[3][2], fam[3][3]), "0.5556", "0.5590"),
    ("s_{2,2}", "0.4552923", tab("s_22"), "0.4467", "0.4564"),
    ("s_{3,1}", "0.4536071", tab("s_31"), "0.4467", "0.4564"),
    ("alpha_{2,3}", "0.6107661", (fam[1][4], fam[1][5]), "0.6000", "0.6124"),
    ("alpha_{2,4}", "0.5757893", (fam[2][4], fam[2][5]), "0.5714", "0.5774"),
    ("alpha_{2,5}", "0.5577610", (fam[3][4], fam[3][5]), "0.5556", "0.5590"),
]
for nm, pr, (val, ok), prev, ub in rows:
    check(f"table {nm}: certificate ok, printed {pr} = floor of certified, > previous {prev}, < upper {ub}",
          ok and floor7(val) == F(pr) and F(pr) > F(prev) and F(pr) < F(ub), f"certified {float(val):.10f}")
for jj in range(1, 7):
    check(f"family j={jj}: s_(1,j) > (j+2)/(2j+3)", fam[jj][0] > F(jj+2, 2*jj+3) and fam[jj][1])
check("table s_{0,1} printed 1.0926142 = floor(rho)", mp.floor(rho*10**7) == 10926142)
for kk, v in (("a_13", F(12, 11)), ("a_14", F(16, 15)), ("a_15", F(20, 19))):
    val = F(tc[kk]["certified_lb"]); check(f"Conj 6 search {kk} within 1e-5 below 4k/(4k-1), not above", v - F(1, 10**5) < val <= v, f"{float(val):.9f}")
check("alpha_{1,2} search reproduces 8/7", abs(F(tc["a_12"]["certified_lb"]) - F(8, 7)) < F(1, 10**5))

# --- conjectured values ----------------------------------------------------------------------------------
sex = max([z for z in mp.polyroots([624, 1424, 892, -1056, -473, 176, 32], maxsteps=200, extraprec=200) if abs(mp.im(z)) < 1e-40], key=lambda z: mp.re(z))
check("sextic largest real root = 0.61076813526568573987... (truncated)", mp.floor(mp.re(sex)*10**20) == 61076813526568573987, mp.nstr(mp.re(sex), 25))
v11 = open(os.path.join(ROOT, "val11.txt")).read().split()[0]
check("val11.txt optimum agrees with sextic root to >= 50 digits", abs(mp.mpf(v11) - mp.re(sex)) < mp.mpf(10)**-50)
check("sextic root < Theorem-1 upper bound sqrt6/4", mp.re(sex) < mp.sqrt(6)/4)

# --- asymptotics: excess * j^3 ~ 5/16 -------------------------------------------------------------------
kk = json.load(open(os.path.join(ROOT, "kkt_G_large.json")))
jl = max(int(z) for z in kk); w5 = [mp.mpf(z) for z in kk[str(jl)][:5]]
Qn = Q.subs(j, jl); aa, bb, c_, d_, e_ = w5
M = mp.matrix([[aa, 0, (jl+1)*c_, 0, 0], [0, bb, 0, (jl+1)*d_, e_], [aa, 0, jl*c_, d_, e_], [0, bb, c_, jl*d_, 0], [0, bb, (jl+1)*c_, 0, 0]])
eig = sorted([mp.re(z) for z in mp.eig(M)[0]], reverse=True); Wl = aa + bb + (jl+1)*(c_+d_) + e_
exc = (eig[1] + c_ + d_)/Wl - mp.mpf(jl+2)/(2*jl+3)
check(f"KKT excess*j^3 at j={jl} close to 5/16", abs(exc*jl**3 - mp.mpf(5)/16) < 0.01, mp.nstr(exc*jl**3, 8))

print("\n" + ("ALL CHECKS PASSED" if not fails else f"{len(fails)} FAILED: {fails}"))
sys.exit(1 if fails else 0)
