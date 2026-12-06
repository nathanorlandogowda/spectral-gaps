# Weighted step-graphon search for R = sup (l1(B) - (l_{n-1}+l_n)/2)/2 over +-1 graphons.
import numpy as np, sys
seed=int(sys.argv[1]); m=int(sys.argv[2]); T=int(sys.argv[3])
rng=np.random.default_rng(seed)
def spec(S,p):
    D=np.sqrt(p); M=S*np.outer(D,D); w,V=np.linalg.eigh(M)
    U=V/np.where(D>1e-15,D,1e-15)[:,None]   # graphon eigenfunction values (normalised sum p u^2 = 1)
    return w,U
def val(w): return (w[-1]-(w[0]+w[1])/2)/2
best=-1
for trial in range(T):
    p=rng.dirichlet(np.ones(m)); S=np.sign(rng.random((m,m))-0.5); S=np.triu(S)+np.triu(S,1).T
    eta=0.5; cur=-9
    for it in range(4000):
        w,U=spec(S,p)
        f=U[:,-1]; g=U[:,:2]
        K=np.outer(f,f)-0.5*g@g.T
        S=np.where(K>=0,1.0,-1.0)
        w,U=spec(S,p); v=val(w)
        G=0.5*(w[-1]*U[:,-1]**2-0.5*(w[0]*U[:,0]**2+w[1]*U[:,1]**2))
        p=p*np.exp(eta*(G-np.dot(p,G))); p/=p.sum()
        if v>cur+1e-15: cur=v
        if it%500==499: eta*=0.7
    if cur>best: best=cur; bp=p.copy(); bS=S.copy()
print(seed,m,'best',repr(best))
np.savez('relaxw_%d.npz'%seed,p=bp,S=bS)
