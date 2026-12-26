# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Reproduce local claims independently of the polynomial search. Standard library."""
from random import Random
from collections import Counter
from pathlib import Path
from fractions import Fraction
from itertools import product
from witnesses import matrix,act,mu
import json

def det(a,b):return a[0]*b[1]-a[1]*b[0]
def mat(V):return [[det(a,b) for b in V] for a in V]
def multiply(V,col):
    return tuple(sum(t*v[i] for t,v in zip(col,V)) for i in range(2))
def column_step(C,br,k,sgn):
    # Columns stored as rows. br is row k of the actual B.
    assert min(C[k])>=0 or max(C[k])<=0
    sign=sgn*(1 if max(C[k])>0 else -1)
    R=[]
    for j,v in enumerate(C):
        m=max(sign*br[j],0)
        R.append([-x for x in v] if k==j else
                 [x+m*y for x,y in zip(v,C[k])] if m else v)
    return R

def both(B,word):
    n=len(B)
    C=D=[[int(i==j) for i in range(n)] for j in range(n)]
    F=[[0]*n for j in range(n)]
    for k in word:
        # Column degrees from tropicalizing the F-polynomial recurrence.
        # Use column k of B, since its entries are the exponents.
        bc=[t[k] for t in B]
        nz=[(j,v) for j,v in enumerate(bc) if v]
        F[k]=[max(max(s*x,0)+sum(s*v*F[j][i] for j,v in nz if s*v>0)
                  for s in (1,-1))-F[k][i] for i,x in enumerate(C[k])]
        C=column_step(C,B[k],k,1)
        D=column_step(D,B[k],k,-1)
        B=mu(B,k)
    for j in range(n):
        assert all(D[j][i]-C[j][i]==sum(B[k][j]*F[k][i] for k in range(n)) for i in range(n))
    return B,C,D

def cut(w,r,first,last,stats):
    n=len(w)+1
    # 0 centre, 1 omitted, 2..r+1 single visits
    R=list(range(2,r+2))
    V0=[(0,1)]+[(x,0) for x in w]
    B=matrix(w)
    C=[[int(i==j) for i in range(n)] for j in range(n)]
    for k in first:
        C=column_step(C,B[k],k,1)
        B=mu(B,k)
    pre=[multiply(V0,a) for a in C]
    assert mat(pre)==B
    Z=[i for i,(x,y) in enumerate(pre) if x<0 and y==0]
    if Z:stats['with_negative_horizontal']+=1
    P=R+[i for i in Z if i not in last]
    if len(P)>r:stats['extra_in_P']+=1
    for k in Z+P:
        C=column_step(C,B[k],k,1)
        B=mu(B,k)
    V=[multiply(V0,a) for a in C]
    assert mat(V)==B
    assert all(V[j][1]==0 and V[j][0]<0 for j in P)
    I=set(range(n))-set(P)
    S=sum(V[j][0]**2 for j in P)
    assert V[1]==(w[0],0)
    assert all(V[i][1]!=0 or V[i][0]>0 for i in I)
    plus=[Fraction(x,y) for x,y in V if y>0]
    minus=[Fraction(x,y) for x,y in V if y<0]
    if plus and minus:
        width=min(plus)-max(minus)
        assert width>=S-1
        if width==S-1:stats['tight_width']+=1
    suffix=[i for i in Z if i in last]+last
    T,C,D=both(B,suffix)
    assert T==act(matrix(w),first+R+last)
    for cols in (C,D):
        assert mat([multiply(V,a) for a in cols])==T
        for j in set(range(n))-set(suffix):
            assert cols[j][j]==1 and min(cols[j])>=0
            if j in P:
                assert all(k==j or x%V[j][0]==0 for k,x in enumerate(cols[j]))
    for j in P:
        if T[1][j] and S>=2:
            stats['changed_edge']+=1
            assert sum(C[j])>1 or sum(D[j])>1
            if sum(C[j])==1:stats['only_minus']+=1
            if sum(D[j])==1:stats['only_plus']+=1
    unused=set(range(n))-set(last)
    for i in unused:
        for j in unused:
            if min(T[1][i],T[i][j],T[j][1])>0:
                assert S==1 and R[0] in (i,j)
                stats['unit_exception_triangles']+=1
    stats['cuts']+=1

def two_returns(stats):
    # Include empty groups, singleton weights, and large/mixed blocks.
    for y,a,b in product(range(5),range(6),range(6)):
        n=1+y+a+b+4
        z=n-1
        Y=list(range(1,y+1)); A=list(range(1+y,1+y+a)); T=list(range(1+y+a,n-4))
        for w in ([1]*(n-1),[2]*(n-1),[1,3,2,1,1,1,1,2,2,1,3,1,1,4,1,1,1,1,1][:n-1]):
            assert len(w)==n-1
            base=act(matrix(w),Y+[0]+A)
            for k in [0]+Y:
                if k==0 and not A:continue
                H=act(base,[k]+T)
                for l in [0]+Y+A:
                    if k==l and not T:continue
                    final=mu(H,l)
                    pos=[i for i,x in enumerate(final[z]) if x>0]
                    neg=[i for i,x in enumerate(final[z]) if x<0]
                    stats['two_return_words']+=1
                    if min(len(pos),len(neg))<4:continue
                    stats['two_return_both_sides_ge_4']+=1
                    pairs=[{i,j} for i in pos for j in neg if final[i][j]>0]
                    if pairs:
                        assert set.intersection(*pairs),(w,Y,A,k,T,l,pairs)
                        stats['two_return_nonempty_pairs']+=1

def main():
    stats=Counter()
    rng=Random(731254)
    for t in range(12000):
        n=rng.randrange(6,11);r=1 if t%3 else 2
        w=[1 if t%4 in (0,1) else rng.choice([1,1,2,3]) for _ in range(n-1)]
        pool=[0]+list(range(2+r,n))
        first=rng.choices(pool,k=rng.randrange(0,8))
        last=rng.choices(pool,k=rng.randrange(0,8))
        cut(w,r,first,last,stats)
    two_returns(stats)
    print(stats)
    Path('audit/separation.json').write_text(json.dumps(stats,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':
    assert __debug__
    main()
