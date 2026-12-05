"""alpha_{2,j+2} = lim max (lambda_2(G) + lambda_{j+2}(co G))/n  (Agarwal et al. 2026). Same graph G for both terms.
Use parametrisation C with e = e_B (makes c+d an eigenvalue of the complement quotient). Need:
 (i) complement: j+2 eigenvalues >= c+d   [h(c+d) < 0, as in proof_C2]
 (ii) G: lambda_2(G) > tau := (j+2)/(2j+3) W - (c+d)   [kappa_G(tau) > 0 and kappa_G(T) < 0 for some T > tau]
where kappa_G = charpoly(Q)/t (quartic; no factor (t+c+d) now)."""
import sympy as sp
a,b,c,d,e,t,j,u=sp.symbols('a b c d e t j u'); R=sp.Rational
P={a:R(1,4)+1/(8*j+8), b:R(1,4)+3/(8*j+24), c:1/(4*j+6), d:1/(4*j+10)}
Q=sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
w=sp.Matrix([[a,b,(j+1)*c,(j+1)*d,e]]); QK=sp.ones(5,1)*w-Q
pK=sp.expand((t*sp.eye(5)-QK).det()); r=sp.expand(sp.cancel((t*sp.eye(5)-Q).det()/t))
eB=sp.factor(sp.solve(sp.numer(sp.together(pK.subs(t,c+d).subs(P))),e)[0])
def sg(expr,name):
    n,dn=sp.fraction(sp.factor(sp.together(expr)))
    pn=sp.Poly(sp.expand(n.subs(j,u+1)),u); pd=sp.Poly(sp.expand(dn.subs(j,u+1)),u)
    f=lambda cs:"all>0" if all(x>0 for x in cs) else ("all<0" if all(x<0 for x in cs) else str([int(sp.sign(x)) for x in cs]))
    print(f"{name}: num deg {pn.degree()} {f(pn.all_coeffs())} | den {f(pd.all_coeffs())}",flush=True)
W=sp.factor(P[a]+P[b]+(j+1)*(P[c]+P[d])+eB); tau=(j+2)*W/(2*j+3)-P[c]-P[d]
kG=r.subs(e,eB).subs(P)
sg(eB,"e_B")
sg(kG.subs(t,tau),"r_G(tau)")
for name,T in [("W/2",W/2),("W/2+c",W/2+P[c])]:
    sg(kG.subs(t,T),f"r_G({name})"); sg(T-tau,f"{name}-tau")
sg(kG.subs(t,0),"r_G(0)")
sg(kG.subs(t,-(P[c]+P[d])),"r_G(-(c+d))")
h=sp.cancel(pK.subs(e,eB).subs(P)/(t-P[c]-P[d])); sg(h.subs(t,P[c]+P[d]),"h(c+d) [<0]")
