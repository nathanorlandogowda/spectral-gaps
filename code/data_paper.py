"""Recompute the explicit quantities printed in the paper (exact where possible)."""
import sys, os
sys.stdout.reconfigure(encoding='utf-8')
import sympy as sp, mpmath as mp
mp.mp.dps = 40
j, s, t, x = sp.symbols('j s t x')
R = sp.Rational
a = R(1,4) + 1/(8*j+8); b = R(1,4) + 3/(8*j+24); c = 1/(4*j+6); d = 1/(4*j+10)
def Qm(e): return sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
E = sp.Symbol('E')
Q = Qm(E); w = sp.Matrix([[a, b, c, d, E]])
r = sp.cancel((t*sp.eye(5) - Q).det() / t)
eA = sp.factor(sp.solve(r.subs(t, -(c+d)), E)[0])
QK = sp.ones(5,1) * sp.Matrix([[a, b, (j+1)*c, (j+1)*d, E]]) - Q
pK = (t*sp.eye(5) - QK).det()
eB = sp.factor(sp.solve(pK.subs(t, c+d), E)[0])
print("eA(j) =", eA); print("eB(j) =", eB)
conj = (j+2)/(2*j+3)
def values(jj):
    out = {}
    for name, ee, comp in (("A", eA, False), ("B", eB, True)):
        ev = sp.N(ee.subs(j, jj), 30)
        M = (QK if comp else Q).subs({E: ev}).subs(j, jj)
        Mm = mp.matrix([[mp.mpf(str(sp.N(M[r_, c_], 35))) for c_ in range(5)] for r_ in range(5)]); eig = sorted([mp.re(z) for z in mp.eig(Mm)[0]], reverse=True)
        W = mp.mpf(str(sp.N((a + b + (j+1)*(c+d) + ee).subs(j, jj), 35)))
        cd = mp.mpf(str(sp.N((c+d).subs(j, jj), 35)))
        if not comp: gap = (eig[1] + cd) / W          # lambda_2 - (-(c+d))
        else: gap = (cd - eig[-1]) / W                 # lambda_{j+2} = c+d, minus lambda_min
        out[name] = (float(ev), float(gap))
    return out
for jj in range(1, 7):
    v = values(jj); cj = float(conj.subs(j, jj))
    print(f"j={jj} conj={cj:.9f}  ThmA explicit gap={v['A'][1]:.9f} (e={v['A'][0]:.6g})  ThmB explicit gap={v['B'][1]:.9f} (e={v['B'][0]:.6g})")
