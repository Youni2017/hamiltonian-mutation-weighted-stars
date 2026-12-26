# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Test the seed statement without a Hamiltonian hypothesis.

Recognize returned initial variables from zero degree columns and dual
unit rows. Test each pair in its actual final positions. No tour finder.
"""
from collections import Counter
from itertools import product
from random import Random
from check_acyclic import extend, visit
from witnesses import matrix, mu

def check_reconstruction(w, outgoing, H, F, old, k, stats):
    """Use the degree matrix to relabel, then compare every arrow independently."""
    labels = set(range(len(H)))
    missing = labels - set(old) - {0}
    slots = labels - set(old.values()) - {k}
    assert len(missing) == len(slots)
    position = {0: k, **old}
    for i in sorted(missing):
        # The missing-leaf rows on the remaining columns form a permutation.
        unit = [j for j in slots if F[i][j]]
        assert len(unit) == 1 and F[i][unit[0]] == 1
        position[i] = unit[0]
        assert F[i][k] == w[i-1]
    assert set(position.values()) == labels
    flipped = set(outgoing) ^ missing
    target = mu(matrix(w, flipped), 0)
    actual = [[H[position[i]][position[j]] for j in range(len(H))]
              for i in range(len(H))]
    assert actual == target, (w, outgoing, flipped, position, actual, target)
    if missing:
        assert actual != mu(matrix(w, outgoing), 0)
        stats['flips_needed'] += 1
    if any(i != j for i,j in old.items()):
        stats['moved_in_reconstruction'] += 1
    if any(w[i-1] > 1 for i in missing):
        stats['heavy_missing'] += 1
    stats['reconstructions'] += 1


def assess(w, outgoing, word, stats):
    n = len(w)+1
    B = [[0]*n for _ in range(n)]
    for i,t in enumerate(w,1):
        B[i][0] = -t if i in outgoing else t
        B[0][i] = -B[i][0]
    I,F = extend(n)
    E = B+I
    for k in word:
        E,F = visit(E,F,k)
    C,H = E[n:],E[:n]
    old = {C.index(I[j]): j for j in range(n) if not any(row[j] for row in F)}
    stats['seeds'] += 1
    if 0 in old:
        q = old[0]
        assert all(H[i][j]==0 for i in range(n) for j in range(n) if q not in (i,j))
        stats['centre_present'] += 1
        return
    checked = set()
    for i in old:
        if i in outgoing:
            continue
        for j in old.keys() & outgoing:
            x,y = old[i],old[j]
            assert H[x][y]==w[i-1]*w[j-1]
            assert not any(H[x][z]>0 and H[z][y]>0 for z in range(n))
            stats['opposite_pairs'] += 1
            if (x,y)!=(i,j):
                stats['moved_pairs'] += 1
            reverse=[k for k in range(n) if H[y][k]>0 and H[k][x]>0]
            if not reverse:
                continue
            assert len(reverse)==1
            k=reverse[0]
            assert F[0]==I[k]
            A=[t for t in range(n) if H[k][t]>0]
            D=[t for t in range(n) if H[t][k]>0]
            assert x in A and y in D and len(A)+len(D)==n-1
            for L in (A,D):
                assert all(H[r][s]==0 for r in L for s in L)
            assert all(H[r][s]>0 for r in A for s in D)
            stats['three_class_pairs'] += 1
            if k not in checked:
                check_reconstruction(w, outgoing, H, F, old, k, stats)
                checked.add(k)
    assert len(checked) <= 1

def run():
    stats=Counter()
    for outgoing in ({2},{2,3}):
        for w in ([1,1,1],[1,2,3]):
            for d in range(7):
                for word in product(range(4),repeat=d):
                    assess(w,outgoing,word,stats)
    r=Random(23125)
    for t in range(8000):
        n=r.randrange(5,11)
        w=[1 if t%3==0 else r.choice((1,1,2,3)) for _ in range(n-1)]
        out={2}|{j for j in range(3,n) if r.randrange(2)}
        labels=list(range(n)) if t%2 else [0]+list(range(3,n))
        word=r.choices(labels,k=r.randrange(1,12))
        assess(w,out,word,stats)
    assert stats['moved_pairs'] and stats['three_class_pairs']
    assert stats['flips_needed'] and stats['moved_in_reconstruction']
    assert stats['heavy_missing']
    print('Seed checks',dict(stats))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run with assertions enabled')
    run()
