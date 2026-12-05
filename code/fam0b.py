import mpmath as mp
mp.mp.dps=50
def V(h,j): return h*(h+j+3+mp.sqrt((h+j+1)**2-4*j))/(2*(h*(h+j+1)+1))
for jj in [1,2,3,4,5,6,8,10,20,50,100,1000,10**4]:
    f=lambda x: V(x,jj)
    hs=mp.findroot(lambda x: mp.diff(f,x),(mp.mpf(2)*jj+1, mp.mpf(4)*jj+6),solver='anderson') if False else None
    # golden-section on [1, 20j+20]
    lo,hi=mp.mpf(0.5),mp.mpf(20*jj+20)
    for _ in range(300):
        m1=lo+(hi-lo)*0.381966; m2=lo+(hi-lo)*0.618034
        if f(m1)<f(m2): lo=m1
        else: hi=m2
    hs=(lo+hi)/2; val=f(hs)
    conj=((2*jj+5)+mp.sqrt(4*jj**2+16*jj+17))/(4*(jj+2)); ours=mp.mpf(4*jj+8)/(4*jj+7); ub=(1+mp.sqrt(mp.mpf(jj+2)/(jj+1)))/2
    print(jj,"h*/j",mp.nstr(hs/jj,10),"val",mp.nstr(val,16),"(val-conj)*j^2",mp.nstr((val-conj)*jj**2,10),"(val-4j+8/4j+7)*j^2",mp.nstr((val-ours)*jj**2,10),"(UB-val)*j^2",mp.nstr((ub-val)*jj**2,10))
