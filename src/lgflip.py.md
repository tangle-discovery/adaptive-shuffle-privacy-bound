---
kind: evidence
---

# src/lgflip.py

```python
# local optimality of the all-T policy in the label game: try every single-node flip to F
import numpy as np, sys
from labelgame import game, hists
from search2 import bound_pair, hs
n=int(sys.argv[1]); H=hists(n); worst=-9
for eps in [0.3,1,2,3,5]:
    e=np.exp(eps); T=1/(e+1); P0,P1=bound_pair(eps,n)
    gs=[e**f for f in (0,0.2,0.4,0.6,0.8,0.9,0.97)]
    hb=[hs(P0,P1,g) for g in gs]
    base={h:T for h in H}
    A=game(e,n,base); assert max(abs(hs(*A,g)-b) for g,b in zip(gs,hb))<1e-12
    for h in H:
        pol=dict(base); pol[h]=0.0; A=game(e,n,pol)
        for g,b in zip(gs,hb): worst=max(worst,hs(*A,g)-b)
    print(n,eps,'max gap over single flips',worst,flush=True)
```
