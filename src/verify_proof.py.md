---
kind: evidence
---

# src/verify_proof.py

```python
# sanity checks for the proof in proof.md
import numpy as np, itertools
from math import comb
from search2 import bound_pair, hs
rng=np.random.default_rng(0); bad=0
# (1) target H equals (1/n) E[(sum of n iid V_T)_+]
for eps in [0.3,1,2,4]:
    e=np.exp(eps)
    for n in [1,2,5,12]:
        for g in [1,e**0.3,e**0.7,e**0.99]:
            tot=0
            for k0 in range(n+1):
                for k1 in range(n+1-k0):
                    pr=comb(n,k0)*comb(n-k0,k1)*(1/(e+1))**(k0+k1)*((e-1)/(e+1))**(n-k0-k1)
                    tot+=pr*max(0,(e-g)*k0+(1-g*e)*k1)
            d=abs(tot/n-hs(*bound_pair(eps,n),g)); bad+= d>1e-12
print('identity (1) failures:',bad)
# (2) convex order V_F <=cx V_T for gamma in [1,e]: compare call functions on a fine grid
bad=0
for eps in [0.1,0.5,1,2,5]:
    e=np.exp(eps)
    for g in np.linspace(1,e,25):
        VT=[(e-g,1/(e+1)),(1-g*e,1/(e+1)),(0,(e-1)/(e+1))]; VF=[(e*(1-g),1/e),(0,1-1/e)]
        mT=sum(v*p for v,p in VT); mF=sum(v*p for v,p in VF); bad+=abs(mT-mF)>1e-12
        for k in np.linspace(1-g*e-1,e,400):
            cT=sum(p*max(0,v-k) for v,p in VT); cF=sum(p*max(0,v-k) for v,p in VF); bad+= cT<cF-1e-12
print('convex order (2) failures:',bad)
# (3) pointwise decomposition (Lemma B'): random eps-DP density vectors
bad=0
for trial in range(20000):
    eps=rng.uniform(0.05,5); e=np.exp(eps)
    base=rng.uniform(0,1); f=base*np.exp(eps*rng.uniform(0,1,5))  # f_a,f_b,f_c...: pairwise ratios <= e
    fa,fb,fc=f[0],f[1],f[2:]
    x=max(fa-fb,0)/(e-1); y=max(fb-fa,0)/(e-1); w=(e*min(fa,fb)-max(fa,fb))/(e-1)
    ok = w>=-1e-12 and abs(e*x+y+w-fa)<1e-9 and abs(x+e*y+w-fb)<1e-9 and np.all(fc-(x+y+w/e)>=-1e-12)
    bad+= not ok
print('decomposition (3) failures:',bad)
```
