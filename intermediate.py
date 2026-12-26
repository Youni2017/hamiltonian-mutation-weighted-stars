# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Small preliminary profile of intermediate orientations, without using the new bounds."""
from witnesses import matrix,mu,parameters
from functools import lru_cache
from pathlib import Path
import json
def cycle(B):
    n=len(B)
    @lru_cache(None)
    def walk(i,mask):
        if mask==0:return () if B[i][0]>0 else None
        for j,x in enumerate(B[i]):
            if x>0 and mask>>j&1:
                r=walk(j,mask^(1<<j))
                if r is not None:return (j,)+r
        return None
    t=walk(0,(1<<n)-2)
    if t is not None:return (0,)+t
def solve(n,p,a,limit):
    groups=[list(range(1,n-p)),list(range(n-p,n))]
    st=matrix([a]*(n-1),groups[1])
    stats=[0,0]
    def walk(B,W,r,s):
        stats[0]+=1
        u,v=n-1-p-r,p-s
        need=max(0,u-n//3)+max(0,v-n//3)+int(0 not in W)
        if len(W)+need>limit:return
        if len(W)==limit:
            stats[1]+=1
            t=cycle(B)
            if t is not None:return dict(word=W,cycle=t)
            return
        for k in [0,*groups[0][:r+1],*groups[1][:s+1]]:
            if W and k==W[-1]:continue
            if need+len(W)==limit and k in W:continue
            y=walk(mu(B,k),W+[k],r+(0<k<n-p and k not in W),s+(k>=n-p and k not in W))
            if y is not None:return y
    return walk(st,[],0,0),stats

def profile(n,p,a):
    nodes=tests=0
    for ell in range(n+2):
        answer,counts=solve(n,p,a,ell)
        nodes+=counts[0];tests+=counts[1]
        if answer:
            print(n,p,a,ell,nodes,answer['word'],flush=True)
            return dict(n=n,p=p,a=a,d=ell,nodes=nodes,tests=tests,**answer)
    raise RuntimeError((n,p,a))
if __name__=='__main__':
    assert __debug__
    data=[profile(n,p,a) for n in range(7,12) for p in range(parameters(n)[1]+1,(n-1)//2) for a in (1,2)]
    Path('audit/intermediate.json').write_text(json.dumps(data,indent=2)+'\n')
