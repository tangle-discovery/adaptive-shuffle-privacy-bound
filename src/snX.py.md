---
kind: evidence
---

# src/snX.py

```python
import numpy as np, sys
from searchn import opt
from search2 import bound_pair, hs
rng=np.random.default_rng(int(sys.argv[1])); eps=float(sys.argv[2]); X0=tuple(map(int,sys.argv[3].split(','))); X1=tuple(map(int,sys.argv[4].split(','))); R=int(sys.argv[5])
n=len(X0); P0,P1=bound_pair(eps,n)
for f in [0.2,0.5,0.8,0.95]:
    g=np.exp(eps*f); hb=hs(P0,P1,g); vals=[opt(eps,g,n,X0,X1,3,rng) for _ in range(R)]
    print(f"X0={X0} X1={X1} eps={eps} g=e^({f}eps) bound={hb:.8f} best={max(vals):.8f} gap={max(vals)-hb:+.3e}",flush=True)
```
