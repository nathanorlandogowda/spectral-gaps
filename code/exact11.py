"""Exact optimum of the 7-part s_{1,1} graph (involution 0<->5, 3<->6).
Quotient B (classes 1, 2, P={0,5}, Q={3,6}, 4) with weights a, b, c, c, d, d, e; antisymmetric eigenvalue -(c+d).
Maximise lambda_2(B) + (c+d) subject to sigma_min(B) = -(c+d), a+b+2c+2d+e = 1 (Lagrange, high precision)."""
import sympy as sp, mpmath as mp
mp.mp.dps = 60
a, b, c, d, e, t, s, al, be, ga = sp.symbols('a b c d e t s al be ga')
B = sp.Matrix([[a, 0, 2*c, 0, 0], [0, b, 0, 2*d, e], [a, 0, c, d, e], [0, b, c, d, 0], [0, b, 2*c, 0, 0]])
p = sp.expand((t * sp.eye(5) - B).det())
print("char poly:", sp.factor(p))
q = p.subs(t, -(c + d))
print("p(-(c+d)) =", sp.factor(q))
L = t + c + d - al * p - be * q - ga * (a + b + 2*c + 2*d + e - 1)
vars_ = [a, b, c, d, e, t, al, be, ga]
eqs = [sp.diff(L, v) for v in [a, b, c, d, e, t]] + [p, q, a + b + 2*c + 2*d + e - 1]
F = sp.lambdify(vars_, eqs, 'mpmath')
x0 = [0.2548, 0.2930, 0.1214, 0.0781, 0.0533, 0.41129, 1, 1, 1]
# better start for multipliers: least squares
import numpy as np
sol = mp.findroot(lambda *v: F(*v), [mp.mpf(v) for v in x0[:6]] + [mp.mpf(0.5), mp.mpf(0.5), mp.mpf(0.3)], tol=1e-50, maxsteps=200)
sol = [sol[i] for i in range(9)]
print({str(v): mp.nstr(z, 30) for v, z in zip(vars_, sol)})
val = sol[5] + sol[2] + sol[3]
print("value =", mp.nstr(val, 50))
Bn = sp.Matrix(B.subs(dict(zip([a, b, c, d, e], [sp.Float(str(z), 60) for z in sol[:5]]))))
print("eigs of B:", [mp.nstr(mp.mpf(str(sp.re(z))), 20) for z in Bn.evalf(60).eigenvals().keys()])
for deg in range(2, 17):
    pol = mp.findpoly(val, deg, maxcoeff=10**8)
    if pol: print("minimal poly guess deg", deg, pol); break
