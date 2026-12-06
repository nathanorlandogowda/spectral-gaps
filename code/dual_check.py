# Numerical sanity check of the duality inequalities (Theorem E) on random looped graphs.
import numpy as np, itertools
rng=np.random.default_rng(1)
def ev(M): return np.sort(np.linalg.eigvalsh(M))[::-1]   # descending
def gap(A,i,j): l=ev(A); n=len(l); return l[i]-l[n-1-j]   # lambda_{i+1}-lambda_{n-j}
def phi(B,i,j): l=ev(B); n=len(l); return l[i-1]-l[n-1-j]  # lambda_i(B)-lambda_{n-j}(B)
def D(A): J=np.ones_like(A); return np.block([[A,J-A],[J-A,A]])
bad=0;cnt=0
for trial in range(3000):
    n=rng.integers(4,13); p=rng.random()
    A=(rng.random((n,n))<p).astype(float); A=np.triu(A); A=A+np.triu(A,1).T
    J=np.ones((n,n)); B=2*A-J; Ab=J-A
    for i in range(1,4):
        for j in range(0,4):
            if i+j+2>n: continue
            cnt+=1
            # (1) 2 gap_{i,j}(A) <= phi_{i,j}(B)
            if 2*gap(A,i,j) > phi(B,i,j)+1e-9: bad+=1; print('ub',n,i,j)
            # (2) gap_{i,j}(D(A)) >= phi_{i,j}(B)
            if gap(D(A),i,j) < phi(B,i,j)-1e-9: bad+=1; print('lb',n,i,j)
            # (3) phi_{i,j}(B) == phi_{j+1,i-1}(-B)
            if abs(phi(B,i,j)-phi(-B,j+1,i-1))>1e-9: bad+=1; print('inv',n,i,j)
    # alpha / beta for looped complement J-A
    lA=ev(A); lAb=ev(Ab); lB=ev(B); lD=ev(D(A)); lDb=ev(D(Ab))
    for i in range(2,4):
        for j in range(2,4):
            if i+j>n: continue
            a=lA[i-1]+lAb[j-1]; ph=lB[i-2]-lB[n-1-(j-2)]
            if 2*a>ph+1e-9: bad+=1; print('alpha ub')
            if lD[i-1]+lDb[j-1] < ph-1e-9: bad+=1; print('alpha lb')
    for i in range(1,4):
        for j in range(1,4):
            if i+j>n: continue
            b=lA[n-i]+lAb[n-j]; ph=lB[j-1]-lB[n-1-(i-1)]
            if 2*b < -ph-1e-9: bad+=1; print('beta lb')
            if lD[2*n-i]+lDb[2*n-j] > -ph+1e-9: bad+=1; print('beta ub')
print('checked',cnt,'(i,j) cases; violations',bad)
