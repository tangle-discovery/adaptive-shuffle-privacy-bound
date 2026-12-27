---
kind: evidence
---

# src/searchn.py

```python
# general adaptive alternating-LP search, n users, domain {a,b,c,...}, X0=(a,c..), X1=(b,c..)
import numpy as np, itertools, sys
from scipy.optimize import linprog
from search2 import bound_pair, hs
def rays(eps,m):
    E=np.exp(eps); subs=[S for k in range(m) for S in itertools.combinations(range(m),k)]
    return np.array([[E if x in S else 1.0 for x in range(m)] for S in subs])
def lp(c,V):
    return linprog(-c,A_eq=V.T,b_eq=np.ones(V.shape[1]),bounds=[(0,None)]*V.shape[0],method='highs').x
def opt(eps,g,n,X0,X1,m,rng,iters=40):
    V=rays(eps,m);K=V.shape[0]
    W=[np.array([lp(rng.standard_normal(K),V) for _ in range(K**t)]).reshape((K,)*t+(K,)) for t in range(n)]
    # multiset permutations: distinct orderings of user values, with weights
    def perms(X):
        d={}
        for p in itertools.permutations(range(n)):
            key=tuple(X[i] for i in p); d[key]=d.get(key,0)+1
        return [(k,v/np.math.factorial(n) if hasattr(np,'math') else v) for k,v in d.items()]
    from math import factorial
    PX=[[(k,v/factorial(n)) for k,v in dict((tuple(X[i] for i in p),0) for p in itertools.permutations(range(n))).items()] for X in (X0,X1)]
    cnt=[{} for _ in range(2)]
    for b,X in enumerate((X0,X1)):
        for p in itertools.permutations(range(n)):
            key=tuple(X[i] for i in p); cnt[b][key]=cnt[b].get(key,0)+1/factorial(n)
    def Rt(t,x): # shape (K,)*(t+1)
        return W[t]*V[:,x].reshape((1,)*t+(K,))
    def bc(arr,t): return arr.reshape(arr.shape+(1,)*(n-1-t))
    best=-1
    for it in range(iters):
        A=[]
        for b in range(2):
            tot=0
            for key,w in cnt[b].items():
                prod=w
                for t in range(n): prod=prod*bc(Rt(t,key[t]),t)
                tot=tot+prod
            A.append(tot)
        D=A[0]-g*A[1]; Em=(D>0); val=D[Em].sum()
        if val<=best+1e-13: break
        best=val
        for t in range(n):
            C=0
            for b,s in ((0,1.0),(1,-g)):
                for key,w in cnt[b].items():
                    prod=w*Em
                    for u in range(n):
                        f=bc(Rt(u,key[u]),u) if u!=t else bc(V[:,key[t]].reshape((1,)*t+(K,)),t)
                        prod=prod*f
                    C=C+s*prod.sum(axis=tuple(range(t+1,n)))
            C=np.broadcast_to(C,(K,)*(t+1))
            Wn=np.array([lp(c,V) for c in C.reshape(-1,K)]).reshape((K,)*(t+1))
            W[t]=Wn
    return best
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); eps=float(sys.argv[3]); R=int(sys.argv[4])
    X0=(0,)+(2,)*(n-1); X1=(1,)+(2,)*(n-1)
    P0,P1=bound_pair(eps,n)
    for f in [0.2,0.5,0.8,0.95]:
        g=np.exp(eps*f); hb=hs(P0,P1,g); vals=[opt(eps,g,n,X0,X1,3,rng) for _ in range(R)]
        print(f"n={n} eps={eps} g=e^({f}eps) bound={hb:.8f} best={max(vals):.8f} gap={max(vals)-hb:+.3e}",flush=True)
```
