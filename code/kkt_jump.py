import sympy as sp, mpmath as mp, json
mp.mp.dps = 60
a,b,c,d,e,t,j,m1,m2,m3 = sp.symbols('a b c d e t j m1 m2 m3')
# scaled variables: c = C/j, d = D/j, e = E/j^2
C,Dd,Ee=sp.symbols('C D E')
Q=sp.Matrix([[a,0,(j+1)*c,0,0],[0,b,0,(j+1)*d,e],[a,0,j*c,d,e],[0,b,c,j*d,0],[0,b,(j+1)*c,0,0]])
r=sp.expand(sp.cancel((t*sp.eye(5)-Q).det()/t)); q=sp.expand(sp.cancel(r.subs(t,-(c+d))/((c+d)*(j+1)))); g=a+b+(j+1)*(c+d)+e-1
L=t+c+d-m1*r-m2*q-m3*g; V=[a,b,c,d,e,t,m1,m2,m3]
eqs=[sp.diff(L,v) for v in [a,b,c,d,e,t]]+[r,q,g]
F=sp.lambdify(V+[j],eqs,'mpmath')
G=json.load(open("kkt_G.json")); s=G["300"]
# need multipliers: re-solve at j=300 from scratch with lsq
import numpy as np
Jm=sp.lambdify([a,b,c,d,e,t,j],sp.Matrix([[sp.diff(cn,v) for cn in [r,q,g]] for v in [a,b,c,d,e,t]]),'numpy')
x=[mp.mpf(z) for z in s["p"]]+[mp.mpf(s["t"])]
Gm=np.array(Jm(*[float(z) for z in x],300),float); m0,*_=np.linalg.lstsq(Gm,np.array([0,0,1,1,0,1.0]),rcond=None)
sol=x+[mp.mpf(z) for z in m0]; jp=300; out={}
for jj in [300,400,600,800,1200,1600,2400,3200,4800,6400,9600,12800,25600,51200,102400]:
    f=mp.mpf(jp)/jj
    guess=[sol[0],sol[1],sol[2]*f,sol[3]*f,sol[4]*f*f,sol[5],sol[6],sol[7],sol[8]]
    S=mp.findroot(lambda *v:F(*v,jj),guess,tol=mp.mpf(10)**-50,maxsteps=200); sol=[S[i] for i in range(9)]; jp=jj
    val=sol[5]+sol[2]+sol[3]; conj=mp.mpf(jj+2)/(2*jj+3)
    out[jj]=[mp.nstr(z,50) for z in sol[:6]]+[mp.nstr(val,55)]
    print(jj, "ex*j^3",mp.nstr((val-conj)*jj**3,12),"(a-1/4)j",mp.nstr((sol[0]-mp.mpf(1)/4)*jj,12),"(b-1/4)j",mp.nstr((sol[1]-mp.mpf(1)/4)*jj,12),
          "(cj-1/4)j",mp.nstr((sol[2]*jj-mp.mpf(1)/4)*jj,12),"(dj-1/4)j",mp.nstr((sol[3]*jj-mp.mpf(1)/4)*jj,12),"ej^2",mp.nstr(sol[4]*jj*jj,12),flush=True)
json.dump(out,open("kkt_G_large.json","w"))
