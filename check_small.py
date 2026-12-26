# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Exact breadth-first search on labelled quivers. Standard library only.

No result of the paper enters the search. For each unseen exchange matrix
test for a tour and try every pivot. States are identified only by equality.
An empty queue certifies exhaustion of the whole finite mutation class.
"""
from collections import deque
import json
import sys
from pathlib import Path

def mutation(A, k):
    B=[list(row) for row in A]
    for i,r in enumerate(A):
        B[i][k],B[k][i]=-A[i][k],-A[k][i]
        if r[k]>0:
            for j,s in enumerate(A[k]):
                if s>0:
                    b=r[k]*s
                    B[i][j]+=b
                    B[j][i]-=b
    return tuple(map(tuple,B))

def find_cycle(A):
    n=len(A)
    stack=[(0,)]
    while stack:
        w=stack.pop()
        if len(w)==n:
            if A[w[-1]][0]>0:
                return w+(0,)
        else:
            stack.extend(w+(j,) for j,x in enumerate(A[w[-1]]) if x>0 and j not in w)
    return None

def solve(n,p,w):
    B=[[0]*n for _ in range(n)]
    for i in range(1,n):
        B[0][i]=w if i<=p else -w
        B[i][0]=-B[0][i]
    origin=tuple(map(tuple,B))
    seen={origin}
    q=deque([(origin,())])
    counts=[]
    while q:
        A,word=q.popleft()
        if len(word)==len(counts):
            counts.append(0)
        counts[-1]+=1
        t=find_cycle(A)
        if t:
            Z=origin
            for k in word:
                Z=mutation(Z,k)
            assert Z==A and sorted(t[:-1])==list(range(n)) and t[0]==t[-1]
            assert min(Z[i][j] for i,j in zip(t,t[1:]))>0
            return dict(distance=len(word),tested=counts,word=list(word),tour=list(t))
        for k in range(n):
            Z=mutation(A,k)
            if Z not in seen:
                seen.add(Z)
                q.append((Z,word+(k,)))
    return dict(distance='infinite',tested=counts,exhausted=len(seen))

def run():
    data={}
    for n in (5,6,7,8):
        for w in (1,2):
            rows=[solve(n,p,w) for p in range((n-1)//2+1)]
            vals=[r['distance'] for r in rows]
            print(n,w,vals,'tested',sum(sum(r['tested']) for r in rows),flush=True)
            data[f'n={n},w={w}']=rows
    assert all(r.get('exhausted')==270 for r in data['n=5,w=1'])
    assert [r['distance'] for r in data['n=5,w=2']]==[5,4,3]
    for w in (1,2):
        assert [r['distance'] for r in data[f'n=6,w={w}']]==[8-w,7-w,6-w]
        for n in (7,8):
            assert [r['distance'] for r in data[f'n={n},w={w}']]==[7,6,5,5]
    return data

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    data=run()
    p=Path(__file__).with_name('small.json')
    if sys.argv[1:]==['--write']:
        p.write_text(json.dumps(data,indent=2)+'\n')
    elif sys.argv[1:]==[]:
        assert data==json.loads(p.read_text())
    else:
        raise SystemExit('Usage: python3 -B check_small.py [--write]')
