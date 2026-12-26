# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Stress the equality case of the two-group gap count.
There are 2L used labels including the centre, plus two omitted representatives.
The check computes endpoint arrows from a single fixed-sign lift, without the
type update rules or degree matrices of the proof.
"""
from itertools import product
from collections import Counter
from pathlib import Path
import json

def det(u,v):return u[0]*v[1]-u[1]*v[0]
def flip(V,k):
    x,y=V[k]
    W=[]
    for a,b in V:
        t=max(0,x*b-y*a)
        W.append((a+t*x,b+t*y))
    W[k]=(-x,-y)
    return W

def perfect(F,G):
    # Alternating paths in the actual arrow graph.
    owner={}
    def aug(i,seen):
        for j,v in enumerate(G):
            if j not in seen and det(F[i],v)>0:
                seen.add(j)
                if j not in owner or aug(owner[j],seen):
                    owner[j]=i
                    return True
        return False
    return all(aug(i,set()) for i in range(len(F)))

def check(V,L,counts):
    counts['orders']+=1
    U,T=V[-2:]
    assert det(U,T)==1
    F=[];G=[]
    for a in V[:-2]:
        x,y=det(a,T),det(U,a)
        if x<0<=y:F.append(a)
        elif y<0<=x:G.append(a)
        else:return
    if len(F)==len(G)==L:
        counts['balanced_sides']+=1
        assert not perfect(F,G),(V,L)
        counts['no_matching']+=1

def layer(L):
    n=2*L
    one,zero=Counter(),Counter()
    for signs in product([1,-1],repeat=n-2):
        # Global reversal fixes the first leaf incoming.
        for w in [[1]*(n-1),[2]*(n-1),[1+(i%3) for i in range(n-1)]]:
            V=[(0,1)]+[(s*a,0) for s,a in zip((1,)+signs,w)]+[(1,0),(-1,0)]
            for j in range(n):
                V=flip(V,j)
                for k in range(j): # second occurrence not adjacent to first
                    H=flip(V,k)
                    for i in range(j+1,n):H=flip(H,i)
                    check(H,L,one)
            check(V,L,zero)
    return dict(L=L,e0=zero,e1=one)
if __name__=='__main__':
    assert __debug__
    data=[]
    for L in range(2,7):
        data.append(layer(L))
        print(data[-1],flush=True)
    Path('audit/matching.json').write_text(json.dumps(data,indent=2)+'\n')
