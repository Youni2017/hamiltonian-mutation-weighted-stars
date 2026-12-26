# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Separate finite check of the order-eleven example on page 20.
Run python3 -B check_order11.py. Use --print to emit the computed JSON.
No other project module, pruning lemma or candidate-distance function is used.
"""
import json
from pathlib import Path
from functools import lru_cache
import sys

N = 11
OUT = (4, 9, 10)
WORD = (0, 1, 2, 0, 3, 4, 5, 6)
TOUR = (7, 9, 0, 3, 5, 4, 2, 8, 10, 6, 1, 7)
# Arrows are stored as a dictionary from (tail, head) to a positive count.

def initial(weights):
    return {((0, j) if j in OUT else (j, 0)): w
            for j, w in enumerate(weights, 1)}

def pivot(arrows, k):
    incoming, outgoing, result = [], [], {}
    for (i,j), w in arrows.items():
        if i == k:
            outgoing.append((j,w))
            result[j,k] = w
        elif j == k:
            incoming.append((i,w))
            result[k,i] = w
        else:
            result[i,j] = w
    for i,left in incoming:
        for j,right in outgoing:
            value = left*right + result.pop((i,j),0) - result.pop((j,i),0)
            if value > 0:
                result[i,j] = value
            if value < 0:
                result[j,i] = -value
    return result

@lru_cache(maxsize=8192)
def has_cycle(edges):
    # Every directed Hamiltonian cycle has a rotation starting at 0.
    # The value for each visited set is a bit mask of all possible endpoints.
    neighbors = [0]*N
    for i,j in edges:
        neighbors[i] |= 1 << j
    layer = {1: 1}
    for _ in range(1,N):
        nxt = {}
        for mask,tips in layer.items():
            choices = 0
            while tips:
                bit = tips & -tips
                choices |= neighbors[bit.bit_length()-1]
                tips -= bit
            choices &= ~mask
            while choices:
                bit = choices & -choices
                nxt[mask | bit] = nxt.get(mask | bit,0) | bit
                choices -= bit
        if not nxt:
            return False
        layer = nxt
    return any((i,0) in edges and layer[(1<<N)-1] & (1<<i) for i in range(N))

def upper(weights):
    graph = initial(weights)
    for k in WORD:
        graph = pivot(graph,k)
    assert TOUR[0] == TOUR[-1] and sorted(TOUR[:-1])==list(range(N))
    multiplicities = [graph.get(edge,0) for edge in zip(TOUR,TOUR[1:])]
    assert min(multiplicities)>0 and has_cycle(frozenset(graph))
    return {'weights':weights, 'cycle_multiplicities':multiplicities}

def shorter(weights):
    groups = {}
    for i,w in enumerate(weights,1):
        groups.setdefault((i in OUT,w),[]).append(i)
    reps, labeled, wins = [[0]*8 for _ in range(3)]
    def visit(graph, used, depth, count):
        reps[depth] += 1
        labeled[depth] += count
        if has_cycle(frozenset(graph)):
            wins[depth] += count
        if depth == 7:
            return
        # Every old label, including consecutive repetitions, is allowed.
        for k in (0,)+used:
            visit(pivot(graph,k),used,depth+1,count)
        # Permutations of the as-yet-unused members of a group fix the prefix.
        for group in groups.values():
            fresh = [k for k in group if k not in used]
            if fresh:
                k = fresh[0]
                visit(pivot(graph,k),used+(k,),depth+1,count*len(fresh))
    visit(initial(weights),(),0,1)
    assert labeled == [N**d for d in range(8)]
    assert not any(wins), wins
    return {**upper(weights),'representatives_by_depth':reps,
            'labeled_words_by_depth':labeled,'successful_by_depth':wins}

def run():
    return {'n':N,'outgoing':list(OUT),'word':list(WORD),'closed_cycle':list(TOUR),
            'shorter_and_witness':[shorter([1]*10),
                shorter([3 if i in OUT else 2 for i in range(1,11)])],
            'witness_only':upper([1,3,1,7,2,9,4,2,1,5])}

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Please run with assertions enabled.')
    data=run()
    if sys.argv[1:]==['--print']:
        print(json.dumps(data, indent=2))
    elif len(sys.argv)==1:
        assert data==json.loads(Path(__file__).with_name('order11.json').read_text())
        print('Order 11 check reproduced for both finite searches and all three tours.')
    else:
        raise SystemExit('Usage: python3 -B check_order11.py [--print]')
