---
kind: evidence
---

# src/pq.py

```python
import numpy as np, sys
from search2 import bound_pair, hs
def conv(dist, step):
    out={}
    for k,v in dist.items():
        for j,w in enumerate(step):
            if w==0: continue
            kk=list(k)
            if j<3: kk[j]+=1
            kk=tuple(kk); out[kk]=out.get(kk,0)+v*w
    return out
def Ppq(eps,n,p,q):
    E=np.exp(eps); r=1-(E+1)*p
    other=[p,p,q,1-2*p-q]
    base={(0,0,0):1.0}
    for _ in range(n-1): base=conv(base,other)
    return conv(base,[E*p,p,r,0]),conv(base,[p,E*p,r,0])
worst=-1
for eps in [0.5,1,2,3,5]:
  for n in [2,3,5,10,20]:
    P0,P1=bound_pair(eps,n); E=np.exp(eps)
    for p in np.linspace(0,1/(E+1),9):
      q=np.exp(-eps)*(1-(E+1)*p)
      A0,A1=Ppq(eps,n,p,q)
      for f in [0,0.2,0.5,0.8,0.95]:
        g=E**f; d=hs(A0,A1,g)-hs(P0,P1,g)
        if d>worst-1e-12 and d>-1e-3: pass
        if d>1e-12: print('VIOL',eps,n,p,f,d)
        worst=max(worst,d)
print('worst',worst)
```
