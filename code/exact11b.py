import sympy as sp, mpmath as mp
mp.mp.dps = 250
a,b,c,d,e,t,al,be,ga = sp.symbols('a b c d e t al be ga')
B = sp.Matrix([[a,0,2*c,0,0],[0,b,0,2*d,e],[a,0,c,d,e],[0,b,c,d,0],[0,b,2*c,0,0]])
p = sp.expand(sp.cancel((t*sp.eye(5)-B).det()/t))
q = sp.expand(sp.cancel(p.subs(t,-(c+d))/(-(c+d))))
L = t+c+d-al*p-be*q-ga*(a+b+2*c+2*d+e-1)
V=[a,b,c,d,e,t,al,be,ga]
eqs=[sp.diff(L,v) for v in [a,b,c,d,e,t]]+[p,q,a+b+2*c+2*d+e-1]
F=sp.lambdify(V,eqs,'mpmath')
x0=['0.254951203891796840876254226501','0.292863534516062468412320210485','0.121297423163100941544920674173','0.0781731694035959858185939230412','0.0532440764587468359843963685846','0.411297542698988812513442072584','-1','-1','0.6107681352656857']
# multipliers for p/t, q/(..) differ: re-solve
sol=mp.findroot(lambda *v:F(*v),[mp.mpf(z) for z in x0],tol=mp.mpf(10)**-240,maxsteps=500)
val=sol[5]+sol[2]+sol[3]
print(mp.nstr(val,80))
open("val11.txt","w").write(mp.nstr(val,240)+"\n"+"\n".join(mp.nstr(sol[i],240) for i in range(9)))
for deg in range(2,41):
    pol=mp.findpoly(val,deg,maxcoeff=10**12,maxsteps=100000)
    if pol: print("deg",deg,pol); break
else: print("no poly deg<=40")
