---
kind: evidence
---

# src/s3b.py

```python
import numpy as np, sys
from search3 import opt
from search2 import bound_pair, hs
rng=np.random.default_rng(int(sys.argv[1])); m=int(sys.argv[2]); eps=float(sys.argv[3])
X0,X1=((0,2,3),(1,2,3)) if m==4 else ((0,2,2),(1,2,2))
P0,P1=bound_pair(eps,3)
for f in [0.3,0.6,0.85,0.95,0.99]:
    g=np.exp(eps*f); hb=hs(P0,P1,g); vals=[opt(eps,g,X0,X1,m,rng)[0] for _ in range(25)]
    print(f"m={m} eps={eps} g=e^({f}eps) bound={hb:.8f} best={max(vals):.8f} gap={max(vals)-hb:+.3e}",flush=True)
```
