"""Conjecture 2 (s_{i,0}, i = j+1): complement of the G_j blow-up. Symbolic proof for all j >= 1."""
import sympy as sp
a,b,c,d,e,t,j,u=sp.symbols('a b c d e t j u')
R=sp.Rational
Q=sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
w=sp.Matrix([[a,b,(j+1)*c,(j+1)*d,e]])
QK=sp.ones(5,1)*w-Q
pK=sp.expand((t*sp.eye(5)-QK).det())
qK=sp.factor(pK.subs(t,c+d)); print("pK(c+d) factor:",qK)
def sgn_poly(expr,name):
    n,dn=sp.fraction(sp.factor(sp.together(expr)))
    pn=sp.Poly(sp.expand(n.subs(j,u+1)),u); pd=sp.Poly(sp.expand(dn.subs(j,u+1)),u)
    f=lambda cs:"all>0" if all(x>0 for x in cs) else ("all<0" if all(x<0 for x in cs) else str([int(sp.sign(x)) for x in cs]))
    print(f"{name}: num deg {pn.degree()} {f(pn.all_coeffs())} | den {f(pd.all_coeffs())}",flush=True)
for name,P in {"C":{a:R(1,4)+1/(8*j+8), b:R(1,4)+3/(8*j+24), c:1/(4*j+6), d:1/(4*j+10)}}.items():
    sols=sp.solve(sp.numer(sp.together(pK.subs(t,c+d).subs(P))),e); print("e solutions:",[sp.factor(s) for s in sols])
    for E in sols:
        E=sp.factor(E); sgn_poly(E,"e")
        W=sp.factor(P[a]+P[b]+(j+1)*(P[c]+P[d])+E)
        h=sp.factor(sp.cancel(pK.subs(e,E).subs(P)/(t-P[c]-P[d])))
        tau=sp.factor((j+2)*W/(2*j+3)-P[c]-P[d])     # need lambda_min(QK) < -tau
        sgn_poly(h.subs(t,-tau),"h(-tau)  [want <0]")
        sgn_poly(h.subs(t,P[c]+P[d]),"h(c+d) [want <0]")
