# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Finite tests of the mixed-orientation theorem using explicit signed matrices."""
from witnesses import mu,act,matrix,tour
from pathlib import Path
from random import Random
from collections import Counter
import json

def search(n,p,weight):
    # All leaves of one direction have identical weights in these tests.
    m=(n+2)//4
    lower=2*m+int(n!=4*m-2)
    groups=[list(range(1,n-p)),list(range(n-p,n))]
    st=matrix([weight]*(n-1),groups[1])
    sizes=[len(g) for g in groups]
    counts=[0,0]
    def walk(B,W,r,s):
        counts[0]+=1
        u,v=sizes[0]-r,sizes[1]-s
        need=max(0,u-n//3)+max(0,v-n//3)+int(0 not in W)
        if len(W)+need>=lower:return
        if need==0:
            counts[1]+=1
            assert not tour(B),(n,p,weight,W)
        if len(W)+1>=lower:return
        for k in [0,*groups[0][:r+1],*groups[1][:s+1]]:
            if W and k==W[-1]:continue
            walk(mu(B,k),W+[k],r+(k!=0 and k<=sizes[0] and k not in W),
                 s+(k>sizes[0] and k not in W))
    walk(st,[],0,0)
    return dict(n=n,p=p,weight=weight,limit=lower-1,nodes=counts[0],tour_calls=counts[1])

def triangles(H):
    if H[1][2]==0:return []
    u,v=(1,2) if H[1][2]>0 else (2,1)
    return [k for k in range(len(H)) if H[v][k]>0 and H[k][u]>0]

def mixed(tests):
    # Reserve one leaf of each direction. Count ALL connectors,
    # including those at endpoints that have no spanning cycle.
    stats=Counter()
    rng=Random(25681)
    for z in range(tests):
        n=rng.randrange(7,14)
        w=[1 if z%3==0 else rng.choice([1,1,2,3]) for _ in range(n-1)]
        out=[2]+[i for i in range(3,n) if rng.getrandbits(1)]
        labels=[0]+rng.sample(range(3,n),rng.randrange(n-2))
        W=labels+rng.choices(labels,k=z%6)
        rng.shuffle(W)
        e=len(W)-len(set(W))
        H=act(matrix(w,out),W)
        K=triangles(H)
        assert len(K)<=e+1,(w,out,W,K)
        if e<=1:
            paths=[k for k in range(n) if H[1][k]*H[k][2]>0]
            assert len(paths)<=1,(w,out,W,paths)
            stats['prefixes_checked']+=1
        if e==2:
            assert len(K)<=2,(w,out,W,K)
            stats['two_extra_checked']+=1
        if e<=1 and K:
            stats['small_with_connector']+=1
            assert not tour(H),(w,out,W,K)
        stats['trials']+=1
        stats['connector_count_'+str(len(K))]+=1
    return stats

if __name__=='__main__':
    assert __debug__
    trials=mixed(12000)
    print(trials,flush=True)
    small=[]
    for n in range(7,13):
        small.extend(search(n,p,a) for p in range((n-1)//2+1) for a in (1,2))
        print(n,sum(t['nodes'] for t in small),sum(t['tour_calls'] for t in small),flush=True)
    Path('audit/mixed.json').write_text(json.dumps(dict(trials=trials,search=small),indent=2,sort_keys=True)+'\n')
