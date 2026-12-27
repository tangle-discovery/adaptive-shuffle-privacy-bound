---
kind: evidence
---

# src/e2e.py

```python
# end-to-end check of Lemmas 1-3 for random adaptive n=2 mechanisms on inputs {a,b,c}
import numpy as np
from search2 import bound_pair, hs
rng=np.random.default_rng(5)
def rand_dp(eps,K):
    # random eps-DP randomizer on 3 inputs with K outputs: columns in the DP cone
    while True:
        base=rng.uniform(0,1,K); M=base[None,:]*np.exp(eps*rng.uniform(0,1,(3,K)))
        # normalize rows by scaling columns isn't possible; use row-normalization then check DP
        M=M/M.sum(1,keepdims=True)
        r=M.max(0)/M.min(0)
        if np.all(r<=np.exp(eps)+1e-12): return M
def decomp(R,e):
    fa,fb,fc=R
    x=np.maximum(fa-fb,0)/(e-1); y=np.maximum(fb-fa,0)/(e-1); w=(e*np.minimum(fa,fb)-np.maximum(fa,fb))/(e-1)
    p=x.sum(); r=w.sum(); lo=fc-x-y-w/e; m=1-2*p-r/e
    comp={0:x/p if p>0 else x,1:y/p if p>0 else y,2:w/r if r>0 else w,3:lo/m if m>1e-15 else lo}
    return p,r,comp
worst_lemma2=0; worst_order=-1; worst_target=-1
for trial in range(300):
    eps=rng.uniform(0.3,3); e=np.exp(eps); K=int(rng.integers(2,5))
    R1=rand_dp(eps,K); R2=[rand_dp(eps,K) for _ in range(K)]
    A=[]
    for b in (0,1):
        A.append(np.array([[0.5*R1[b,z1]*R2[z1][2,z2]+0.5*R1[2,z1]*R2[z1][b,z2] for z2 in range(K)] for z1 in range(K)]))
    # Sim_b z-marginal
    p1,r1,c1=decomp(R1,e)
    def u(b,p,r): return [e*p,p,r,0] if b==0 else [p,e*p,r,0]
    def o(p,r): return [p,p,r/e,1-2*p-r/e]
    v=lambda g:[e-g,1-g*e,e*(1-g),0]
    for b in (0,1):
        S=np.zeros((K,K))
        for J in (0,1):
            for l1 in range(4):
                w1=(u(b,p1,r1) if J==0 else o(p1,r1))[l1]
                if w1<=0: continue
                for z1 in range(K):
                    pz1=w1*c1[l1][z1]
                    p2,r2,c2=decomp(R2[z1],e)
                    for l2 in range(4):
                        w2=(u(b,p2,r2) if J==1 else o(p2,r2))[l2]
                        S[z1]+=0.5*pz1*w2*c2[l2]
        worst_lemma2=max(worst_lemma2,np.abs(S-A[b]).max())
    for g in [1,e**0.3,e**0.6,e**0.9]:
        tot=0
        for l1 in range(4):
            for z1 in range(K):
                pz=o(p1,r1)[l1]*c1[l1][z1]
                if pz<=0: continue
                p2,r2,_=decomp(R2[z1],e)
                for l2 in range(4):
                    tot+=pz*o(p2,r2)[l2]*max(0,v(g)[l1]+v(g)[l2])
        hsim=tot/2; hmech=np.maximum(A[0]-g*A[1],0).sum(); ht=hs(*bound_pair(eps,2),g)
        worst_order=max(worst_order,hmech-hsim); worst_target=max(worst_target,hsim-ht)
print('Lemma2 max |Sim marginal - A_s|:',worst_lemma2)
print('max H(mech)-H(Sim) (should be <=0):',worst_order)
print('max H(Sim)-H(target) (should be <=0):',worst_target)
```
