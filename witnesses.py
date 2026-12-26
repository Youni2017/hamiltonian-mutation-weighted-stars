# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Direct integer mutation, explicit tours, and a small-order distance check."""
from random import Random
from pathlib import Path
from functools import lru_cache
import json

def matrix(w,out=()):
    n=len(w)+1
    B=[[0]*n for _ in range(n)]
    for i,v in enumerate(w,1):
        B[i][0]=(-v if i in out else v)
        B[0][i]=-B[i][0]
    return B

def mu(B,k):
    """Use signed arrow counts, with no vector representation."""
    r=B[k]
    return [[-x if k in (i,j) else
             x+max(t[k],0)*max(r[j],0)-max(-t[k],0)*max(-r[j],0)
             for j,x in enumerate(t)] for i,t in enumerate(B)]

def act(B,word):
    for k in word:B=mu(B,k)
    return B

def parameters(n):
    m=(n+2)//4
    y=m if n==4*m+1 else m-1
    return (m,y,2*m+y+2) if n!=10 else (2,3,9)

def balanced_trial(w):
    n=len(w)+1
    m=(n+2)//4
    assert n>=7
    leaves=iter(range(1,n))
    def part(d):return [next(leaves) for _ in range(d)]
    if n==4*m-2:
        A=part(m-2);X=part(1);I=part(1);T=part(m-1);U=part(m-1);V=part(m-1)
        out=X+T+V
        W=[0]+A+X+I+T
        cycle=[]
        for i,z in enumerate(A+I):
            cycle.extend([U[i],V[i],z,T[i]])
            if i==0:cycle+=X
            if i==1:cycle.append(0)
    else:
        A=part(m);T=part(m);U=part(m-int(n<=4*m));V=part(m-int(n<4*m))
        out=T+V
        W=[0]+A+T
        cycle=[0]+[z for i in range(m) for group in (U,V,A,T) if i<len(group) for z in [group[i]]]
        # If one or two leaves are missing, start at the shortened list.
        if n<=4*m:
            cycle=[0]+([V[-1]] if n==4*m else [])+[A[-1],T[-1]]+[z for g in zip(U,V,A,T) for z in g]
    assert abs(2*len(out)-(n-1))<=1 and len(W)==2*m+int(n!=4*m-2)
    H=act(matrix(w,out),W)
    assert sorted(cycle)==list(range(n))
    ar=[H[i][j] for i,j in zip(cycle,cycle[1:]+cycle[:1])]
    assert min(ar)>0,(n,W,cycle,ar)
    return dict(word=W,cycle=cycle,arrows=ar,out=out)

def near_trial(w):
    n=len(w)+1
    m=(n-1)//4
    assert n==4*m+1 and m>=2
    r1=1
    C=list(range(2,m+2));U=list(range(m+2,2*m+2))
    T=list(range(2*m+2,3*m+1));V=list(range(3*m+1,n))
    out=T+V
    W=[0,r1]+T+C
    cycle=[z for b in zip(U,V,C,T+[0]) for z in b]
    cycle.insert(2,r1)
    assert len(W)==2*m+1 and len(out)==2*m-1 and sorted(cycle)==list(range(n))
    H=act(matrix(w,out),W)
    ar=[H[i][j] for i,j in zip(cycle,cycle[1:]+cycle[:1])]
    assert min(ar)>0,(W,cycle,ar)
    return dict(word=W,cycle=cycle,arrows=ar,out=out)

def trial(w,p=0):
    n=len(w)+1
    m,y,d=parameters(n)
    Y=list(range(1,y+1))
    A=list(range(y+1,y+m+1)); T=list(range(y+m+1,y+2*m+1)); U=list(range(y+2*m+1,n))
    assert p<=y
    out=Y[:p]
    W=Y[p:]+[0]+A+[Y[0] if n==10 else 0]+T
    if n==10:
        cycle=[A[0],T[0],0,U[0],Y[1],A[1],T[1],Y[0],U[1],Y[2]]
    else:
        cycle=[g[i] for i in range(m) for g in (T,A,U,Y) if len(g)>i]+[0]
    assert len(W)==d-p
    H=act(matrix(w,out),W)
    assert sorted(cycle)==list(range(n))
    ar=[H[i][j] for i,j in zip(cycle,cycle[1:]+cycle[:1])]
    assert min(ar)>0,(n,W,cycle,w)
    return dict(word=W,cycle=cycle,arrows=ar)

def tour(B):
    n=len(B)
    @lru_cache(None)
    def visit(i,rest):
        if not rest:return B[i][0]>0
        return any(rest>>j&1 and x>0 and visit(j,rest^(1<<j)) for j,x in enumerate(B[i]))
    return visit(0,(1<<n)-2)

def exclude_shorter(n,a):
    # Equal weights. New leaves are interchangeable. Search all words
    # below the candidate with at most floor(n/3) omitted at success.
    w=[a]*(n-1)
    limit=parameters(n)[2]-1
    stats=[0,0]
    def walk(B,word,seen):
        stats[0]+=1
        needed=max(0,n-1-len(seen-{0})-n//3)+int(0 not in seen)
        if needed==0:
            stats[1]+=1
            assert not tour(B),(w,word)
        if len(word)+max(1,needed)>limit:return
        choices=seen|{0}
        if len(choices)<n:choices=choices|{len(choices)}
        for k in sorted(choices):
            if word and word[-1]==k:continue
            if k in seen and needed+len(word)+1>limit:continue
            walk(mu(B,k),word+[k],seen|{k})
    walk(matrix(w),[],set())
    return dict(n=n,weight=a,limit=limit,nodes=stats[0],tour_calls=stats[1])

def main():
    rng=Random(271822)
    ntest=bal=near=0
    for n in range(7,53):
        m,y,d=parameters(n)
        for w in [[1]*(n-1),[rng.randint(1,100) for _ in range(n-1)],[1+int(i%2==0) for i in range(n-1)]]:
            for p in range(y+1):
                trial(w,p);ntest+=1
            balanced_trial(w);bal+=1
            if n%4==1:near_trial(w);near+=1
    print('Verified',ntest,'and',bal,flush=True)
    small=[exclude_shorter(n,a) for n in range(7,11) for a in [1,2]]
    out=dict(trials=ntest,balanced=bal,near=near,near_example=near_trial([1]*12),small=small,balanced_examples={n:balanced_trial([1]*(n-1)) for n in [7,8,9,10]},unit_examples={n:trial([1]*(n-1)) for n in [7,10,14,42]})
    Path('audit/witnesses.json').write_text(json.dumps(out,indent=2)+'\n')
    print(small)
if __name__=='__main__':
    assert __debug__
    main()
