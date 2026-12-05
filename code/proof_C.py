"""Symbolic proof for all j >= 1 (parametrisation C)."""
import sympy as sp
a,b,c,d,e,t,j,u=sp.symbols('a b c d e t j u')
R=sp.Rational
P={a:R(1,4)+1/(8*j+8), b:R(1,4)+3/(8*j+24), c:1/(4*j+6), d:1/(4*j+10)}
Q=sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
r=sp.expand(sp.cancel((t*sp.eye(5)-Q).det()/t))
q=sp.expand(sp.cancel(r.subs(t,-(c+d))/((c+d)*(j+1))))
E=sp.factor(sp.solve(q,e)[0].subs(P)); print("e(j) =",E)
kap=sp.factor(sp.cancel(r.subs(e,E).subs(P)/(t+P[c]+P[d])))
num_k,den_k=sp.fraction(sp.together(kap))
W=sp.factor(P[a]+P[b]+(j+1)*(P[c]+P[d])+E); print("W(j) =",W)
tau=sp.factor(R(1,1)*(j+2)/(2*j+3)*W-P[c]-P[d])
def sgn_poly(expr,name):
    n,dn=sp.fraction(sp.factor(sp.together(expr)))
    pn=sp.Poly(sp.expand(n.subs(j,u+1)),u); pd=sp.Poly(sp.expand(dn.subs(j,u+1)),u)
    cn=pn.all_coeffs(); cd=pd.all_coeffs()
    print(f"{name}: numerator deg {pn.degree()} coeff signs(u=j-1):", "all>0" if all(x>0 for x in cn) else ("all<0" if all(x<0 for x in cn) else [sp.sign(x) for x in cn]),
          "| denominator:", "all>0" if all(x>0 for x in cd) else ("all<0" if all(x<0 for x in cd) else [sp.sign(x) for x in cd]))
    return pn,pd
sgn_poly(E,"e")
k_tau=kap.subs(t,tau); sgn_poly(k_tau,"kappa(tau)")
for Tname,T in [("W/2",W/2),("W/2+c",W/2+P[c]),("(j+2)/(2j+3)*W",(j+2)*W/(2*j+3))]:
    sgn_poly(kap.subs(t,T),f"kappa(T={Tname})"); sgn_poly(T-tau,f"T-tau ({Tname})")
