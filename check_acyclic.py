# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Check Lemma 4.2 by extended exchange matrices and tropical degrees.
Uses integer products to test G^T C = I without computing g-vectors by mutation.
The two signs are evolved separately. This program imports no project modules.
"""
from itertools import combinations, product
from collections import Counter

def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]

def transpose(A):
    return [list(row) for row in zip(*A)]

def multiply(A,B):
    cols=transpose(B)
    return [[sum(x*y for x,y in zip(row,col)) for col in cols] for row in A]

def minus(A,B):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]

def extend(n):
    return identity(n), [[0]*n for _ in range(n)]

def visit(E,F,k):
    n=len(F)
    out=[r[:] for r in F]
    for i in range(n):
        powers=[max(s*E[n+i][k],0) +
                sum(max(s*E[j][k],0)*F[i][j] for j in range(n)) for s in (1,-1)]
        out[i][k]=max(powers)-F[i][k]
    def entry(i,j):
        if i==k or j==k: return -E[i][j]
        a,b=E[i][k],E[k][j]
        return E[i][j]+(abs(a)*b+a*abs(b))//2
    return [[entry(i,j) for j in range(n)] for i in range(2*n)],out

def audit(B,depth):
    n=len(B)
    I,F=extend(n)
    Aplus,Aminus=([[(i==j)-max(0,-s*B[i][j]) for j in range(n)]
                   for i in range(n)] for s in (1,-1))
    stats=Counter()
    def check(plus,minus_sign,omitted,d):
        E,U=plus
        Em,Um=minus_sign
        C,Cm=E[n:],Em[n:]
        assert U==Um and min(map(min,U))>=0
        assert minus(Cm,C)==multiply(U,E[:n])
        # Recover the decoration at each zero degree column as the
        # unit vector pairing with that column and no other column.
        D=[[0]*n for _ in range(n)]
        moved=False
        for j,col in enumerate(transpose(U)):
            if not any(col):
                i=C.index(I[j])
                D[i][j]=1
                moved |= (i != j)
        for i in omitted:
            assert D[i]==I[i] and transpose(D)[i]==I[i]
        G=minus(D,multiply(Aplus,U))
        Gm=minus(D,multiply(Aminus,U))
        assert multiply(transpose(G),C)==I
        assert multiply(transpose(Gm),Cm)==I
        assert minus(Gm,G)==multiply(B,U)
        stats['cases']+=1
        stats['moved']+=int(moved)
        stats['omitted_rows']+=len(omitted)
        if d:
            for k in range(n):
                check(visit(E,U,k),visit(Em,Um,k),omitted-{k},d-1)
    check((B+I,F),([[-x for x in r] for r in B]+I,F),set(range(n)),depth)
    return stats

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    total=Counter()
    for n,cap,depth in [(3,2,5),(4,1,3)]:
        edges=list(combinations(range(n),2))
        layer=Counter()
        for weights in product(range(cap+1),repeat=len(edges)):
            B=[[0]*n for _ in range(n)]
            for (i,j),w in zip(edges,weights):
                B[i][j],B[j][i]=w,-w
            layer.update(audit(B,depth))
        assert layer['cases']==(cap+1)**len(edges)*sum(n**j for j in range(depth+1))
        print(n,cap,depth,dict(layer))
        total.update(layer)
    print('All acyclic checks passed.',dict(total))
