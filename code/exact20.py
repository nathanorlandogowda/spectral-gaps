import sympy as sp, mpmath as mp
mp.mp.dps = 250
al,be,r,q,e,S,m1,m2,m3 = sp.symbols('al be r q e S m1 m2 m3')
t=sp.symbols('t')
B = sp.Matrix([[0,be,0,2*q,0],[al,0,2*r,0,e],[0,be,r,q,e],[al,0,r,q,0],[0,be,2*r,0,e]])
p = sp.expand((t*sp.eye(5)-B).det())
print(sp.factor(p))
c1 = sp.expand(p.subs(t,r+q)); c2 = sp.expand(p.subs(t,S)); c3 = al+be+2*r+2*q+e-1
L = (r+q) - S - m1*c1 - m2*c2 - m3*c3
V=[al,be,r,q,e,S,m1,m2,m3]
eqs=[sp.diff(L,v) for v in [al,be,r,q,e,S]]+[c1,c2,c3]
F=sp.lambdify(V,eqs,'mpmath')
x0=[0.292866,0.254957,0.0781690,0.121298,0.053242,-0.4113006,1,1,0.61]
import numpy as np
Jm=sp.lambdify(V[:6],sp.Matrix([[sp.diff(c,v) for c in [c1,c2,c3]] for v in V[:6]]),'numpy')
G=np.array(Jm(*x0[:6]),float); rhs=np.array([0,0,1,1,0,-1.0])
m0,*_=np.linalg.lstsq(G,rhs,rcond=None); print("res",np.linalg.norm(G@m0-rhs))
sol=mp.findroot(lambda *v:F(*v),[mp.mpf(z) for z in x0[:6]]+[mp.mpf(z) for z in m0],tol=mp.mpf(10)**-240,maxsteps=500)
sol=[sol[i] for i in range(9)]
val=sol[2]+sol[3]-sol[5]
print(mp.nstr(val,80)); print([mp.nstr(z,20) for z in sol[:6]])
v11=mp.mpf(open("val11.txt").read().split()[0])
print("diff from s11 value:", mp.nstr(val-v11,10))
for deg in range(2,30):
    pol=mp.findpoly(val,deg,maxcoeff=10**12,maxsteps=200000)
    if pol: print("deg",deg,pol); break
