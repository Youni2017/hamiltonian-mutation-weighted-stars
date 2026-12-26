# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Test the repeated-leaf lists, the two return tables, and displayed tours."""
from itertools import product
from random import Random
from collections import Counter
from witnesses import act, matrix, mu

def identify(A,groups):
    n=len(A)
    assert sorted(sum(groups,[]))==list(range(n))

def lists(H,w,entries):
    out=[[0]*len(H) for _ in H]
    for left,right,coeff in entries:
        for i,j in product(left,right):
            assert i!=j and not out[i][j]
            out[i][j]=coeff*w[i]*w[j]
            out[j][i]=-out[i][j]
    assert H==out

def step(v,w,k,initial=False):
    x,y=v[k]
    sign=-1 if initial or y<0 else 1
    result=[]
    for j,(s,t) in enumerate(v):
        r=w[k]**2 * max(0,sign*(x*t-y*s))
        result.append((-x,-y) if k==j else (s+r*x,t+r*y))
    return result

def match(v,w,H):
    for i,(a,b) in enumerate(v):
        for j,(s,t) in enumerate(v):
            assert H[i][j] == w[i]*w[j]*(a*t-b*s)

def check_prefix(w,Y,A,T,U,a,b,k,H,first):
    # Check the coordinates as printed, in addition to all determinants.
    v=[(0,1)]+[(1,0)]*(len(w)-1)
    for j in Y:
        v=step(v,w,j,initial=True)
    for j in [0]+A:
        v=step(v,w,j)
    assert v == [(0,-1)]+[(a-1,1)]*len(Y)+[(-1,0)]*len(A)+[(1,0)]*len(T+U)
    match(v,w,H)
    for j in [k]+T:
        v=step(v,w,j)
    t=a+b-1
    if k==0:
        expected=[(b,1)]+[(t,1)]*len(Y)+[(-1,-1)]*len(A)
    else:
        d=w[k]**2
        expected=[(0,-1) if a else (b*(d-1)-d,d-1)]
        expected.extend((t,1) if j!=k else (1-a,-1) for j in Y)
        expected.extend([(d*t-1,d)]*len(A))
    assert v==expected+[(-1,0)]*len(T)+[(1,0)]*len(U)
    match(v,w,first)
    return v

def cases(weights,Y,A,T,U,stats):
    x=Y[0]
    P=Y[1:]
    C,X=[0],[x]
    a,b=(sum(weights[i]**2 for i in R) for R in [A,T])
    d=weights[x]**2
    rho=1-d*max(1-a,0)
    H=act(matrix(weights[1:]),Y+C+A)
    identify(H,[C,Y,A,T,U])
    after_x=mu(H,x)
    I=T+U
    lists(after_x,weights,[(C,I,rho),(X,I,1),(I,P,1),(I,A,d),(P,A,1),
          (A,X,1),(X,C,a-1),(C,P,a-1),(A,C,1-(a-1)*d)])
    after_t=act(after_x,T)
    lists(after_t,weights,[(C,U,rho),(X,U,1),(U,P,1),(U,A,d),(T,C,rho),
          (T,X,1),(P,T,1),(A,T,d),(P,A,1),(X,P,b),(C,P,a-1+b*max(0,rho)),
          (X,C,a-1+b*max(0,-rho)),(A,X,1-b*d),(A,C,1-(a-1+b)*d)])
    stats['lists']+=1
    for k in ([0,x] if a else [x]):
        first=act(mu(H,k),T)
        vectors=check_prefix(weights,Y,A,T,U,a,b,k,H,first)
        stats['prefixes']+=1
        for ell in C+Y+A:
            if k==ell and not b:continue
            Z=mu(first,ell)
            match(step(vectors,weights,ell),weights,Z)
            z=U[0]
            pos={j for j,v in enumerate(Z[z]) if v>0}
            neg={j for j,v in enumerate(Z[z]) if v<0}
            if min(len(pos),len(neg))<4:continue
            pairs=[(i,j) for i in pos for j in neg if Z[i][j]>0]
            if k==0:
                if ell==0:
                    left,right=set(Y+T),set(A+C)
                    start,end=(T[0],None) if b==1 else (None,0)
                    row='c1' if b==1 else 'c2'
                elif ell in Y:
                    left,right=set(Y+C+T)-{ell},set(A+[ell])
                    start,end=None,ell
                    row='cY'
                else:
                    left,right={ell},set(A)-{ell}
                    if b:
                        left.update(C+Y)
                        right.update(T)
                        start,end=(None,T[0]) if b==1 else (ell,None)
                        row='cA1' if b==1 else 'cA2'
                    else:
                        if a>1:left.update(Y)
                        if weights[ell]>1:right.add(0)
                        else:assert not pairs
                        start,end=None,0
                        row='cA0'
            else:
                assert ell==x or (ell==0 and a>0)
                assert len(T)>=3
                left=set(P+A+[ell])
                right=set(T)
                start,end=ell,None
                if ell==0:
                    right.add(x)
                    row='xc'
                elif a or d==1:
                    right.add(0)
                    row='xxA' if a else 'xx1'
                else:
                    left.add(0)
                    row='xx2'
            assert left==pos and right==neg, (row,pos,neg,left,right)
            assert all(i==start or j==end for i,j in pairs), (row,pairs)
            stats[row]+=1

def tours():
    # Vertex labels follow the stated block order. The final zero of a
    # cyclic list is implicit in the zip below when the first vertex is 0.
    examples=[
        (9,[3,4,7,8],[0,1,2,3,4],[0,6,8,2,4,5,7,1,3]),
        (10,[2,4,5,8,9],[0,1,2,3,4,5],[6,8,1,4,2,7,9,3,5,0]),
        (8,[2,7],[0,1,2,3,4],[5,1,3,2,6,7,4,0]),
        (11,[2,3,9,10],[0,1,2,3,4,5,6],[7,9,4,2,1,6,0,8,10,5,3]),
        (11,[4,9,10],[0,1,2,0,3,4,5,6],[7,9,0,3,5,4,2,8,10,6,1])]
    rng=Random(528)
    for n,out,word,cycle in examples:
        assert sorted(cycle)==list(range(n))
        for k in range(25):
            w=[1 if k==0 else rng.randrange(1,10**6+1) for _ in range(n-1)]
            Z=act(matrix(w,out),word)
            assert all(Z[i][j]>0 for i,j in zip(cycle,cycle[1:]+cycle[:1]))
    for w,word,cyc,arrows in [(1,[0,1,2,3,4],[0,1,3,2,5,4,0],[1,1,1,2,1,1]),
                              (2,[0,1,2,3],[0,4,5,1,3,2,0],[2,4,4,16,4,6])]:
        Z=act(matrix([w]*5,[2,5]),word)
        assert [Z[i][j] for i,j in zip(cyc,cyc[1:])]==arrows

def main():
    rng=Random(25511)
    stats=Counter()
    for ny,na,nt in product(range(1,6),range(6),range(6)):
        n=5+ny+na+nt
        labels=iter(range(1,n))
        Y,A,T,U=[[next(labels) for _ in range(m)] for m in (ny,na,nt,4)]
        for trial in range(7):
            w=[1]+[1 if trial==0 else rng.choice([1,1,2,3]) for _ in range(n-1)]
            cases(w,Y,A,T,U,stats)
    assert len(stats)==12
    tours()
    print('Repeated-leaf lists and case tables',dict(stats))
    print('Five block tours at 25 weight assignments each and both order-six witnesses passed.')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    main()
