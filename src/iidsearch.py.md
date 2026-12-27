---
kind: evidence
---

# src/iidsearch.py

```python
import numpy as np, sys
from iid import *
eps=float(sys.argv[1]); n=int(sys.argv[2]); V=rays(eps); rng=np.random.default_rng(int(sys.argv[3]))
P0,P1=bound_pair(eps,n)
verts=[]
for t in range(400):
    r=linprog(rng.standard_normal(7),A_eq=V.T,b_eq=np.ones(3),bounds=[(0,None)]*7,method='highs'); verts.append(np.round(r.x,12))
verts=np.unique(np.array(verts),axis=0); print('nverts',len(verts))
gs=np.exp(eps*np.array([0,0.3,0.6,0.8,0.9,0.95,0.99]))
hb=np.array([hs(P0,P1,g) for g in gs])
def gap(lam):
    lam=np.abs(lam); lam=lam/lam.sum(); W=lam@verts
    A0,A1=shuffle_pair(W,V,n); return max(hs(A0,A1,g)-b for g,b in zip(gs,hb))
best=-9
for t in range(60):
    lam=rng.dirichlet(0.3*np.ones(len(verts)))
    res=minimize(lambda l:-gap(l),lam,method='Nelder-Mead',options={'maxiter':300})
    best=max(best,-res.fun)
print(f'eps={eps} n={n} best gap {best:+.3e}',flush=True)
```
