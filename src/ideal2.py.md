---
kind: evidence
---

# src/ideal2.py

```python
import numpy as np, itertools
from search2 import bound_pair, hs
def R(p,eps,x):
    E=np.exp(eps); r=1-(E+1)*p; q=r/E
    return {0:[E*p,p,r,0],1:[p,E*p,r,0],2:[p,p,q,1-2*p-q]}[x]
worst=-1
for eps in [1,2,3]:
    E=np.exp(eps); ps=np.linspace(0,1/(E+1),6); P0,P1=bound_pair(eps,2)
    for f in [0,0.3,0.6,0.9]:
        g=E**f; hb=hs(P0,P1,g); best=-1
        for p1 in ps:
            for p2s in itertools.product(ps,repeat=4):
                A=[]
                for b in (0,1):
                    M=np.zeros((4,4))
                    for z1 in range(4):
                        M[z1]=0.5*R(p1,eps,b)[z1]*np.array(R(p2s[z1],eps,2))+0.5*R(p1,eps,2)[z1]*np.array(R(p2s[z1],eps,b))
                    A.append(M)
                best=max(best,np.maximum(A[0]-g*A[1],0).sum())
        print(eps,f,hb,best,best-hb); worst=max(worst,best-hb)
```
