# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Exact depth search on raw matrices. Relabel ONLY leaves of identical weight and direction.
The bound for pruning uses only proportional rows at the omitted leaves and the centre visit.
"""
from witnesses import matrix,mu
from profile_star import profile
from collections import Counter
from pathlib import Path
import json
def cycle(B):
    n=len(B)
    out=[sum(1<<j for j,x in enumerate(r) if x>0) for r in B]
    if min(out)==0 or any(all(x>=0 for x in r) for r in B):return False
    failed=set()
    def visit(at,mask):
        if not mask:return bool(out[at]&1)
        key=(mask<<6)|at
        if key in failed:return False
        opts=mask&out[at]
        while opts:
            b=opts&-opts;opts-=b
            if visit(b.bit_length()-1,mask^b):return True
        failed.add(key);return False
    return visit(0,(1<<n)-2)

def solve(w,p,limit):
    n=len(w)+1
    groups={}
    for i,t in enumerate(w,1):groups.setdefault((i<=p,t),[]).append(i)
    pools=list(groups.values())
    cap=n//3
    counter=Counter()
    def visit(H,word,S,r,s):
        counter['nodes']+=1
        need=max(0,p-r-cap)+max(0,n-1-p-s-cap)+int(0 not in S)
        if len(word)+need>limit:return
        if need==0:
            counter['tour_calls']+=1
            if cycle(H):raise AssertionError((p,w,word))
        if len(word)==limit:return
        options=[0]+[i for i in sorted(S) if i]
        for g in pools:
            j=next((i for i in g if i not in S),None)
            if j is not None:options.append(j)
        for k in options:
            if need+len(word)==limit and k in S:continue
            if word and k==word[-1]:continue
            # If adjacent pivots commute, keep only lexicographically minimal candidates.
            if word and k<word[-1] and H[k][word[-1]]==0:continue
            visit(mu(H,k),word+[k],S|{k},r+int(0<k<=p and k not in S),s+int(k>p and k not in S))
    visit(matrix(w,range(1,p+1)),[],set(),0,0)
    return dict(w=w,p=p,n=n,limit=limit,stats=counter)

if __name__=='__main__':
    assert __debug__
    rows=[]
    for n in range(7,13):
        for p in range((n-1)//2+1):
            patterns=[[1]*(n-1),[2]*(n-1),[3]*p+[1]*(n-1-p)]
            if not p:patterns.pop()
            if n<=10 or p>=3:
                patterns.append([2 if j in [1,p+1] else 1 for j in range(1,n)])
            for w in patterns:rows.append(solve(w,p,profile(n,p)-1))
        print(n,len(rows),sum(r['stats']['nodes'] for r in rows),flush=True)
    Path('audit/shorter.json').write_text(json.dumps(rows,indent=2)+'\n')
