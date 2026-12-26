# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Explicit words and Hamiltonian tours for all orientations of an integral star.
Labels 1,...,n-1 are leaves, label 0 is the centre. Inputs are original weights.
"""
from witnesses import act, matrix, parameters,trial,balanced_trial,near_trial
from random import Random
from pathlib import Path
from collections import Counter
import json

def profile(n,p):
    assert n>=7 and 0<=p<=(n-1)//2
    _,y,d=parameters(n);m=(n+2)//4
    H=2*m+(n!=4*m-2)
    t=n-H-1+int(n in (7,11))
    if p<=y:return d-p
    return H+int(p<t)

def build(w,p):
    n=len(w)+1
    assert all(isinstance(i,int) and i>=1 for i in w)
    assert 0<=p<=(n-1)//2 and n>=7
    _,y,d=parameters(n);m=(n+2)//4
    h=2*m+int(n!=4*m-2)
    t=n-h-1+int(n in (7,11))
    r=n-4*m
    if p<=y:
        z=trial(w,p)
        return dict(z,out=list(range(1,p+1)),kind='inward')
    if p==(n-1)//2:
        z=balanced_trial(w)
        if len(z['out'])!=p:
            z['out']=[i for i in range(1,n) if i not in z['out']]
            # Reversing all arrows reverses the cycle.
            z['cycle']=[z['cycle'][0]]+z['cycle'][:0:-1]
            z['arrows'].reverse()
        return dict(z,kind='balanced')
    if p>=t and r==1:
        return dict(near_trial(w),kind='near')
    leaves=iter(range(1,n))
    def part(size):
        assert size>=0
        return [next(leaves) for _ in range(size)]
    cycle=[]
    def add(X,j):
        if j<len(X):cycle.append(X[j])
    if p>=t:
        if r==-1 and p==2*m-2:
            R=part(1);T=part(m-1);C=part(m);U=part(m-1);V=part(m-1)
            W=[0]+R+T+C
            # Insert R, the last C, and c after T_1.
            for j in range(m-1):
                cycle.extend([U[j],V[j],C[j],T[j]])
                if not j:cycle+=R+[C[-1],0]
            kind='extra_block'
        else:
            u,v={-2:(m-1,m-1),-1:(m-1,m-1),0:(m,m-1)}[r]
            R=part({-2:2,-1:3,0:1}[r]);T=part(u-1);C=part(u);U=part(u);V=part(v)
            W=[0]+R+T+C
            for j in range(u):
                cycle.append(U[j])
                if j>=u-v:cycle.append(V[j-(u-v)])
                add(R,j)
                cycle.extend([C[j],(T+[0])[j]])
            kind='insertions'
    else:
        u=m-int(r<0);v=m-int(r<=0)
        s=p-v
        A=part(m-s);Z=part(int(r==-1));T=part(s);C=part(u);U=part(u);V=part(v)
        assert len(A)>=2 and (s>=1 or r==1)
        W=[0]+A+[0]+Z+T+C
        G=T+A
        for j in range(u):
            cycle.append(U[j])
            if j>=u-v:cycle.append(V[j-(u-v)])
            if j==0:cycle+=[0]+Z
            cycle.append(C[j])
            cycle.append(G[j])
            if j==0 and u<m:cycle.append(G[-1])
        kind='plateau'
    assert next(leaves,None) is None
    assert len(T+V)==p
    return dict(word=W,cycle=cycle,out=T+V,kind=kind)

def check(w,p):
    z=build(w,p)
    H=act(matrix(w,z['out']),z['word'])
    cycle=z['cycle']
    assert sorted(cycle)==list(range(len(w)+1))
    ar=[H[i][j] for i,j in zip(cycle,cycle[1:]+cycle[:1])]
    assert min(ar)>0,(len(w)+1,p,w,z,ar)
    assert len(z['word'])==profile(len(w)+1,p),(len(w)+1,p,z)
    assert len(z['out'])==p
    assert z.get('arrows',ar)==ar
    z['arrows']=ar
    return z
def shortest(weights, outgoing):
    """Realize a shortest word on the user's labeling. Centre 0, leaf i has weights[i-1].
    outgoing is an iterable of labels at the heads of arrows leaving 0.
    """
    weights=list(weights)
    if len(weights)<6 or any(type(v) is not int or v<=0 for v in weights):
        raise ValueError('Expected positive integer weights for at least six leaves')
    out=set(outgoing)
    leaves=set(range(1,len(weights)+1))
    if any(type(i) is not int or i not in leaves for i in out):
        raise ValueError('Outgoing labels must be leaf indices from 1 through n-1')
    reverse=2*len(out)>len(leaves)
    small=leaves-out if reverse else out
    m=len(small)
    # The partition is weight-independent. Obtain the index pattern at unit weights.
    model=build([1]*len(weights),m)
    perm={0:0}
    old=set(model['out'])
    perm.update(zip(sorted(old),sorted(small)))
    perm.update(zip(sorted(leaves-old),sorted(leaves-small)))
    word=[perm[k] for k in model['word']]
    tour=[perm[k] for k in model['cycle']]
    if reverse:tour.reverse()
    if len(word)!=profile(len(weights)+1,m) or sorted(tour)!=list(range(len(weights)+1)):
        raise ArithmeticError('The constructed word or tour has the wrong size')
    return dict(distance=len(word),word=word,cycle=tour)

def audit_labeled():
    rng=Random(82023)
    count=0
    for n in [7,8,9,10,11,12,13,14,15,16,17,22,29]:
        for q in range(n):
            w=[rng.randint(1,40) for i in range(1,n)]
            out=rng.sample(range(1,n),q)
            z=shortest(w,out)
            H=act(matrix(w,out),z['word'])
            cycle=z['cycle']
            assert all(H[i][j]>0 for i,j in zip(cycle,cycle[1:]+cycle[:1]))
            count+=1
    return count

def main():
    rng=Random(23122026);counts=Counter()
    for n in range(7,42):
        for p in range((n-1)//2+1):
            for w in [[1]*(n-1),[1+int(j%3==0) for j in range(n-1)],[rng.randint(1,57) for _ in range(n-1)]]:
                counts[check(w,p)['kind']]+=1
        print(n,' '.join(str(profile(n,p)) for p in range((n-1)//2+1)),flush=True)
    sample=[check([1]*(n-1),p) for n,p in [(11,3),(11,4),(14,3),(15,5),(16,5),(17,5),(42,12)]]
    Path('audit/profile.json').write_text(json.dumps(dict(counts=counts,examples=sample,labeled=audit_labeled()),indent=2)+'\n')
    print(counts)
if __name__=='__main__':
    assert __debug__
    main()
