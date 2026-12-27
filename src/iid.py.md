---
kind: evidence
---

# src/iid.py

```python
# non-adaptive, all other users hold the same value c; canonical rays over {a,b,c}
import numpy as np, itertools, sys
from math import comb, factorial
from scipy.optimize import linprog, minimize
from search2 import bound_pair, hs
def rays(eps):
    E=np.exp(eps); subs=[S for k in range(3) for S in itertools.combinations(range(3),k)]
    return np.array([[E if x in S else 1.0 for x in range(3)] for S in subs])
def compositions(n,k):
    if k==1: yield (n,); return
    for i in range(n+1):
        for r in compositions(n-i,k-1): yield (i,)+r
def shuffle_pair(W,V,n):
    R=W[:,None]*V; K=len(W)
    lf=[np.log(float(factorial(i))) for i in range(n+1)]
    logRc=np.log(np.maximum(R[:,2],1e-300))
    A0={};A1={}
    for k in compositions(n-1,K):
        lm=lf[n-1]-sum(lf[x] for x in k)+sum(k[s]*logRc[s] for s in range(K) if k[s]>0)
        if any(k[s]>0 and R[s,2]<=0 for s in range(K)): continue
        m=np.exp(lm)
        for s in range(K):
            kk=list(k);kk[s]+=1;kk=tuple(kk)
            A0[kk]=A0.get(kk,0)+m*R[s,0]; A1[kk]=A1.get(kk,0)+m*R[s,1]
    return A0,A1
```
