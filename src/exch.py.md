---
kind: evidence
---

# src/exch.py

```python
# test exchange inequality E_k with arbitrary weights
import numpy as np, sys
def T_counts(e,k,b,with1):
    # law of (n0,n1) labels-counts for k users, all T steps; with1: user1 among them
    p=1/(e+1); d={(0,0):1.0}
    def conv(d,v):
        o={}
        for (a,c),w in d.items():
            for l,pv in enumerate(v):
                if pv==0: continue
                key=(a+(l==0),c+(l==1)); o[key]=o.get(key,0)+w*pv
        return o
    m=k-1 if with1 else k
    for _ in range(m): d=conv(d,[p,p,1-2*p])
    if with1: d=conv(d,[e*p,p,0] if b==0 else [p,e*p,0])
    return d
def add(d1,d2,s1,s2,tag=None):
    o={}
    for k,v in d1.items(): o[(tag,)+k]=o.get((tag,)+k,0)+s1*v
    for k,v in d2.items(): o[(tag,)+k]=o.get((tag,)+k,0)+s2*v
    return o
def hs(P,Q,g): return sum(max(0,P.get(x,0)-g*Q.get(x,0)) for x in set(P)|set(Q))
rng=np.random.default_rng(0); worst=-1
for trial in range(4000):
    eps=rng.uniform(0.2,5); e=np.exp(eps); k=int(rng.integers(1,7))
    a=rng.random(2)*(rng.random()<0.9); bt=rng.random(2)*(rng.random()<0.7)
    g=np.exp(eps*rng.uniform(-1,1))
    L=[];R=[]
    for b in (0,1):
        # all-T(k+1)
        R.append(add(T_counts(e,k+1,b,True),T_counts(e,k+1,b,False),a[b],bt[b]))
        # F then all-T(k)
        d={}
        for lab,(al,be) in {'M':(a[b]*k/(k+1)/e, a[b]/(k+1)+bt[b]/e),'LO':(a[b]*k/(k+1)*(1-1/e), bt[b]*(1-1/e))}.items():
            d.update(add(T_counts(e,k,b,True),T_counts(e,k,b,False),al,be,tag=lab))
        L.append(d)
    gap=hs(L[0],L[1],g)-hs(R[0],R[1],g)
    if gap>worst: worst=gap; arg=(eps,k,a,bt,g)
print(worst,arg)
```
