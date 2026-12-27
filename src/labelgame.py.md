---
kind: evidence
---

# src/labelgame.py

```python
# Conjecture G check: adaptive label game with per-step choice F (p=0) or T (p=1/(e+1)); exact rational arithmetic via fractions optional
import numpy as np, itertools, sys
from search2 import bound_pair, hs
LAB=4 # D0,D1,M,LO
def user1(e,p,b): r=1-(e+1)*p; return [e*p,p,r,0] if b==0 else [p,e*p,r,0]
def other(e,p): r=1-(e+1)*p; q=r/e; return [p,p,q,1-2*p-q]
def game(e,n,policy):
    # policy: dict label-history tuple -> p ; returns dict over label sequences for b=0,1
    out=[]
    for b in (0,1):
        dist={}
        def rec(h,used,prob):
            t=len(h)
            if t==n: dist[h]=dist.get(h,0)+prob; return
            p=policy[h]; k=n-t
            u1=user1(e,p,b); ot=other(e,p)
            for l in range(LAB):
                pr=0
                if not used: 
                    if u1[l]>0: rec(h+(l,),True,prob*u1[l]/k)
                    if k>1 and ot[l]>0: rec(h+(l,),False,prob*ot[l]*(k-1)/k)
                else:
                    if ot[l]>0: rec(h+(l,),True,prob*ot[l])
        rec((),False,1.0); out.append(dist)
    return out
def hists(n):
    H=[]
    for t in range(n):
        H+= list(itertools.product(range(LAB),repeat=t))
    return H
if __name__=="__main__":
    n=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
    H=hists(n)
    for eps in [0.5,1,2,3,5]:
        e=np.exp(eps); P0,P1=bound_pair(eps,n); T=1/(e+1)
        for f in [0,0.3,0.6,0.85,0.97]:
            g=e**f; hb=hs(P0,P1,g); best=-1
            for rs in range(6):
                pol={h:(T if rng.random()<0.5 else 0.0) for h in H}
                cur=hs(*game(e,n,pol),g); improved=True
                while improved:
                    improved=False
                    for h in H:
                        old=pol[h]; pol[h]=T if old==0 else 0.0
                        v=hs(*game(e,n,pol),g)
                        if v>cur+1e-14: cur=v; improved=True
                        else: pol[h]=old
                best=max(best,cur)
            print(f"n={n} eps={eps} g=e^({f}eps) bound={hb:.10f} game_best={best:.10f} gap={best-hb:+.2e}",flush=True)
```
