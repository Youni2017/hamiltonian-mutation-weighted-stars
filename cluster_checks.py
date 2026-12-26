# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Star identities tested directly via principal-coefficient and degree recurrences.
All matrices except B are stored as lists of columns. Python integers throughout.
"""
from random import Random
from collections import Counter
from pathlib import Path
import json
from witnesses import matrix,mu
from separation_tests import column_step

def evolve(B,word,sgn):
    n=len(B)
    H=[[sgn*x for x in r] for r in B]
    C=[[int(i==j) for i in range(n)] for j in range(n)]
    F=[[0]*n for _ in range(n)]
    # Mutate G by the inverse transpose of the same elementary column change.
    G=[c[:] for c in C]
    for k in word:
        m=[max((1 if max(C[k])>0 else -1)*a,0) for a in H[k]]
        G[k]=[sum(m[j]*G[j][i] for j in range(n))-G[k][i] for i in range(n)]
        Ck=C[k]
        F[k]=[max(max(t*Ck[i],0)+sum(max(t*H[j][k],0)*F[j][i] for j in range(n))
                  for t in (1,-1))-F[k][i] for i in range(n)]
        C=column_step(C,H[k],k,1)
        H=mu(H,k)
    return H,C,G,F

def test(w,out,W,stats):
    n=len(w)+1;L=range(n)
    B=matrix(w,out)
    H,C,G,F=evolve(B,W,1)
    K,D,Gm,Fm=evolve(B,W,-1)
    assert K==[[-x for x in row] for row in H] and F==Fm
    J=[j for j in L if any(F[j])]
    inactive={}
    for j in L:
        for i in L:
            assert D[j][i]==C[j][i]+sum(F[k][i]*H[k][j] for k in L)
            assert Gm[j][i]==G[j][i]+sum(B[i][k]*F[j][k] for k in L)
        if j in J:
            for i in L:
                assert G[j][i]==sum(max(-B[i][t],0)*F[j][t] for t in L)-F[j][i]
        else:
            assert sum(G[j])==1 and min(G[j])>=0
            inactive[G[j].index(1)]=j
    for A in (G,Gm):
        for row in zip(*A):assert min(row)>=0 or max(row)<=0
    stats['seeds']+=1
    if 0 in inactive:
        k=inactive[0]
        assert all(not H[i][j] for i in L if i!=k for j in L if j!=k)
        stats['centre_returned']+=1
        return
    S=[i for i in L if i not in inactive]
    assert all(F[j][i]==0 for i in inactive for j in J)
    a,b=[v[0] for v in C],[v[0] for v in D]
    for i,l in inactive.items():
        assert (b[l],a[l])==((0,w[i-1]) if i in out else (w[i-1],0))
    for j in L:
        for i in S:
            assert C[j][i]-sum(max(-B[t][i],0)*C[j][t] for t in L)==D[j][i]-sum(max(B[t][i],0)*D[j][t] for t in L)
        assert all(H[j][k]==b[j]*a[k]-a[j]*b[k] for k in L)
        if j in J:
            x=[C[j][i] if i in out else D[j][i] for i in S if i]
            assert a[j]*b[j]+sum(t*t for t in x)==1
            stats['norms']+=1
    con=[j for j in L if a[j]*b[j]>0]
    if con:
        assert len(con)==1
        k=con[0]
        assert a[k]==b[k]==-1
        assert all((a[j]==0<b[j] or b[j]==0<a[j]) for j in L if j!=k)
        assert all(F[j][0]==int(j==k) for j in L)
        stats['triangle_form']+=1
    else:stats['opposite_quadrants']+=1
    if 1 in inactive and 2 in inactive:
        assert H[inactive[1]][inactive[2]]==w[0]*w[1]
        stats['fixed_pair']+=1
    if any(i!=j for i,j in inactive.items()):stats['permuted_initial_labels']+=1

if __name__=='__main__':
    assert __debug__
    R=Random(972113)
    stats=Counter()
    for trial in range(6500):
        n=R.randrange(5,11)
        w=[1 if trial%2 else R.choice([1,1,2,3]) for _ in range(n-1)]
        out=[2]+[i for i in range(3,n) if R.getrandbits(1)]
        pool=list(range(n)) if trial%3==0 else [0]+list(range(3,n))
        W=R.choices(pool,k=R.randrange(1,12))
        if trial%5==0:W=[0]+W
        try:test(w,out,W,stats)
        except Exception:
            print(w,out,W);raise
    print(stats)
    Path('audit/cluster.json').write_text(json.dumps(stats,sort_keys=True,indent=2)+'\n')
