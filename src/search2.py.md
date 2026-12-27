---
kind: evidence
---

# src/search2.py

```python
import numpy as np, itertools, sys
from scipy.optimize import linprog
from math import comb
# n=2 adaptive search. domain {0:a=x1^0, 1:b=x1^1, 2:c=x2}. canonical outputs: subsets S of {0,1,2} except full set
def rays(eps, m=3):
    E=np.exp(eps); subs=[S for k in range(m) for S in itertools.combinations(range(m),k)]
    V=np.array([[E if x in S else 1.0 for x in range(m)] for S in subs])  # K x m
    return subs,V
def bound_pair(eps,n):
    E=np.exp(eps); q=2/(E+1); P0={};P1={}
    for C in range(n):
        pc=comb(n-1,C)*q**C*(1-q)**(n-1-C)
        for A in range(C+1):
            pa=pc*comb(C,A)/2**C
            for d,pd in ((1,E/(E+1)),(0,1/(E+1))):
                k0=(A+d,C-A+1-d); k1=(A+1-d,C-A+d)
                P0[k0]=P0.get(k0,0)+pa*pd; P1[k1]=P1.get(k1,0)+pa*pd
    return P0,P1
def hs(P,Q,g):
    keys=set(P)|set(Q); return sum(max(0,P.get(k,0)-g*Q.get(k,0)) for k in keys)
def dist(W1,W2,V):
    R1=W1[:,None]*V  # K x 3 : R1[z,x]
    K=V.shape[0]
    A=[]
    for b in (0,1):
        M=np.zeros((K,K))
        for z1 in range(K):
            R2=W2[z1][:,None]*V
            M[z1]=0.5*R1[z1,b]*R2[:,2]+0.5*R1[z1,2]*R2[:,b]
        A.append(M)
    return A
def feasible_random(V,rng):
    K,m=V.shape
    c=rng.standard_normal(K)
    r=linprog(c,A_eq=V.T,b_eq=np.ones(m),bounds=[(0,None)]*K,method='highs')
    return r.x
def opt(eps,g,rng,iters=30):
    subs,V=rays(eps); K=V.shape[0]
    W1=feasible_random(V,rng); W2=[feasible_random(V,rng) for _ in range(K)]
    best=-1
    for it in range(iters):
        A0,A1=dist(W1,W2,V); D=A0-g*A1; Emask=(D>0).astype(float)
        val=(D*Emask).sum()
        if val<=best+1e-13: break
        best=val
        # optimize W1: objective sum_{z1} W1[z1]*coef[z1]
        coef=np.zeros(K)
        for z1 in range(K):
            R2=W2[z1][:,None]*V
            for b,s in ((0,1.0),(1,-g)):
                t=0.5*V[z1,b]*R2[:,2]+0.5*V[z1,2]*R2[:,b]
                coef[z1]+=s*(Emask[z1]*t).sum()
        r=linprog(-coef,A_eq=V.T,b_eq=np.ones(3),bounds=[(0,None)]*K,method='highs'); W1=r.x
        R1=W1[:,None]*V
        for z1 in range(K):
            c2=np.zeros(K)
            for b,s in ((0,1.0),(1,-g)):
                c2+=s*Emask[z1]*(0.5*R1[z1,b]*V[:,2]+0.5*R1[z1,2]*V[:,b])
            r=linprog(-c2,A_eq=V.T,b_eq=np.ones(3),bounds=[(0,None)]*K,method='highs'); W2[z1]=r.x
    return best,W1,W2
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    for eps in [0.5,1.0,2.0,3.0]:
        P0,P1=bound_pair(eps,2)
        for g in [1.0,np.exp(eps/4),np.exp(eps/2),np.exp(eps*0.75),np.exp(eps*0.9)]:
            hb=hs(P0,P1,g)
            vals=[opt(eps,g,rng)[0] for _ in range(40)]
            print(f"eps={eps} g={g:.4f} bound={hb:.6f} best={max(vals):.6f} gap={max(vals)-hb:+.3e}",flush=True)
```
