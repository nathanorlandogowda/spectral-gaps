import sympy as sp, mpmath as mp
mp.mp.dps=200
h,x=sp.symbols('h x',positive=True)
V=h*(h+4+sp.sqrt(h**2+4*h))/(2*(h+1)**2)
f=sp.lambdify(h,V,'mpmath'); df=sp.lambdify(h,sp.diff(V,h),'mpmath')
hs=mp.findroot(df,mp.mpf('4.1394')); val=f(hs)
print("h*",mp.nstr(hs,40)); print("s01 >=",mp.nstr(val,60))
for deg in range(2,13):
    p=mp.findpoly(val,deg,maxcoeff=10**9)
    if p: print("val minpoly deg",deg,p); break
for deg in range(2,13):
    p=mp.findpoly(hs,deg,maxcoeff=10**9)
    if p: print("h* minpoly deg",deg,p); break
