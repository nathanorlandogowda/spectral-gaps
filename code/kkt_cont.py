"""Exact (high-precision) optimum of family G_j for j = 1..N by Newton continuation on the KKT system.
Optimum structure: sigma_min(quot) = -(c+d) (active), lambda_2 = root t of quartic r(t) = p(t)/t."""
import sympy as sp, mpmath as mp, json, sys
mp.mp.dps = 40
a,b,c,d,e,t,j,m1,m2,m3 = sp.symbols('a b c d e t j m1 m2 m3')
Q=sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
r=sp.expand(sp.cancel((t*sp.eye(5)-Q).det()/t))
q=sp.expand(sp.cancel(r.subs(t,-(c+d))/((c+d)*(j+1))))
g=a+b+(j+1)*(c+d)+e-1
L=t+c+d-m1*r-m2*q-m3*g
V=[a,b,c,d,e,t,m1,m2,m3]
eqs=[sp.diff(L,v) for v in [a,b,c,d,e,t]]+[r,q,g]
F=sp.lambdify(V+[j],eqs,'mpmath')
x=[mp.mpf(s) for s in ['0.254951203891796840876254226501','0.292863534516062468412320210485','0.121297423163100941544920674173','0.0781731694035959858185939230412','0.0532440764587468359843963685846','0.411297542698988812513442072584']]
# initial multipliers by solving linear system at j=1
import numpy as np
Jm=sp.lambdify([a,b,c,d,e,t,j],sp.Matrix([[sp.diff(cn,v) for cn in [r,q,g]] for v in [a,b,c,d,e,t]]),'numpy')
G=np.array(Jm(*[float(z) for z in x],1),float); rhs=np.array([0,0,1,1,0,1.0]); m0,*_=np.linalg.lstsq(G,rhs,rcond=None)
sol=x+[mp.mpf(z) for z in m0]
N=int(sys.argv[1]); out={}
jj=1
while jj<=N:
    s=mp.findroot(lambda *v:F(*v,jj),sol,tol=mp.mpf(10)**-35,maxsteps=100)
    sol=[s[i] for i in range(9)]
    val=sol[5]+sol[2]+sol[3]; conj=mp.mpf(jj+2)/(2*jj+3)
    out[jj]={"val":mp.nstr(val,35),"p":[mp.nstr(z,35) for z in sol[:5]],"t":mp.nstr(sol[5],35)}
    if jj<=30 or jj%50==0 or jj in (40,60,80,100,150,200,300,500,1000,2000,5000):
        print(f"j={jj} val={mp.nstr(val,15)} excess={mp.nstr(val-conj,6)} ex*j^3={mp.nstr((val-conj)*jj**3,8)} a={mp.nstr(sol[0],8)} b={mp.nstr(sol[1],8)} cj={mp.nstr(sol[2]*jj,8)} dj={mp.nstr(sol[3]*jj,8)} ej2={mp.nstr(sol[4]*jj*jj,8)}",flush=True)
    # predict next by linear extrapolation in scaled variables is unnecessary for small steps
    jj+=1
json.dump(out,open("kkt_G.json","w"))
