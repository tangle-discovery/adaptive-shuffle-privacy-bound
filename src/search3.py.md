---
kind: evidence
---

# src/search3.py

```python
import numpy as np, itertools, sys
from scipy.optimize import linprog
from search2 import bound_pair, hs
def rays(eps,m):
    E=np.exp(eps); subs=[S for k in range(m) for S in itertools.combinations(range(m),k)]
    return np.array([[E if x in S else 1.0 for x in range(m)] for S in subs])
def lp(c,V):
    r=linprog(-c,A_eq=V.T,b_eq=np.ones(V.shape[1]),bounds=[(0,None)]*V.shape[0],method='highs'); return r.x
def rand(V,rng): return lp(rng.standard_normal(V.shape[0]),V)
def opt(eps,g,X0,X1,m,rng,iters=40):
    V=rays(eps,m);K=V.shape[0]
    W1=rand(V,rng); W2=np.array([[*rand(V,rng)] for _ in range(K)]); W3=np.array([[rand(V,rng) for _ in range(K)] for _ in range(K)])
    perms=list(itertools.permutations(range(3)))
    best=-1
    for it in range(iters):
        R1=W1[:,None]*V; R2=W2[:,:,None]*V[None]; R3=W3[:,:,:,None]*V[None,None]
        A=[sum(R1[:,X[p[0]]][:,None,None]*R2[:,:,X[p[1]]][:,:,None]*R3[:,:,:,X[p[2]]] for p in perms)/6 for X in (X0,X1)]
        D=A[0]-g*A[1]; Em=(D>0); val=D[Em].sum()
        if val<=best+1e-13: break
        best=val
        # W1
        c=np.zeros(K)
        for X,s in ((X0,1.0),(X1,-g)):
            for p in perms:
                c+=s/6*V[:,X[p[0]]]*(Em*R2[:,:,X[p[1]]][:,:,None]*R3[:,:,:,X[p[2]]]).sum((1,2))
        W1=lp(c,V); R1=W1[:,None]*V
        C=np.zeros((K,K))
        for X,s in ((X0,1.0),(X1,-g)):
            for p in perms:
                C+=s/6*R1[:,X[p[0]]][:,None]*V[None,:,X[p[1]]]*(Em*R3[:,:,:,X[p[2]]]).sum(2)
        for z1 in range(K): W2[z1]=lp(C[z1],V)
        R2=W2[:,:,None]*V[None]
        C3=np.zeros((K,K,K))
        for X,s in ((X0,1.0),(X1,-g)):
            for p in perms:
                C3+=s/6*Em*R1[:,X[p[0]]][:,None,None]*R2[:,:,X[p[1]]][:,:,None]*V[None,None,:,X[p[2]]]
        for z1 in range(K):
            for z2 in range(K): W3[z1,z2]=lp(C3[z1,z2],V)
    return best,(W1,W2,W3)
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); m=int(sys.argv[2]); restarts=int(sys.argv[3])
    X0,X1=((0,2,3),(1,2,3)) if m==4 else ((0,2,2),(1,2,2))
    for eps in [1.0,2.0,3.0]:
        P0,P1=bound_pair(eps,3)
        for g in [1.0,np.exp(eps/2),np.exp(eps*0.8)]:
            hb=hs(P0,P1,g); vals=[opt(eps,g,X0,X1,m,rng)[0] for _ in range(restarts)]
            print(f"m={m} eps={eps} g={g:.4f} bound={hb:.6f} best={max(vals):.6f} gap={max(vals)-hb:+.3e}",flush=True)
```
