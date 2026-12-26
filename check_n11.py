# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Finite audit of the two final cases in Proposition 7.2.
Run with python3 -B check_n11.py. Standard library only.
Labels 1 through 6 are numbered in order of first visit. Label 1 is
incoming. Unvisited leaves 7 through 10 have unit weight. The test uses
no matching, vector, or distance-formula code.
"""
from itertools import combinations, product
from functools import lru_cache

N = 11

def endpoint(outgoing, weights, word):
    B = [[0]*N for _ in range(N)]
    for i, w in enumerate(weights, 1):
        B[0][i] = w if i in outgoing else -w
        B[i][0] = -B[0][i]
    for k in word:
        for i in range(N):
            if B[i][k] <= 0:
                continue
            for j, b in enumerate(B[k]):
                if b > 0:
                    B[i][j] += B[i][k] * b
                    B[j][i] = -B[i][j]
        for i in range(N):
            B[i][k] = -B[i][k]
            B[k][i] = -B[k][i]
    return tuple(tuple(j for j, x in enumerate(row) if x > 0) for row in B)

@lru_cache(None)
def has_tour(graph):
    @lru_cache(None)
    def finish(i, used):
        if used == (1 << N) - 1:
            return 0 in graph[i]
        return any(finish(j, used | (1 << j)) for j in graph[i] if not (used & (1 << j)))
    return finish(0, 1)

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    # Positive control from the worked example in the manuscript.
    graph = endpoint({4,9,10}, (1,)*10, (0,1,2,0,3,4,5,6))
    assert has_tour(graph)
    print('Eight-step positive control passed.')
    for u, v in [(2,2), (3,1)]:
        shapes, wins, tested = set(), 0, 0
        # Seven incoming and three outgoing leaves. Choose the outgoing
        # visits after label 1. The last v unused leaves point outwards.
        for positions in combinations(range(2,7), 3-v):
            outgoing = set(positions) | set(range(N-v, N))
            assert len(outgoing)==3 and 1 not in outgoing
            for weights in product((1,2,3), repeat=6):
                graph = endpoint(outgoing, weights+(1,)*4, tuple(range(7)))
                tested += 1
                shapes.add(graph)
                wins += has_tour(graph)
        print(f'(u,v)=({u},{v})   tests={tested}   distinct labeled supports={len(shapes)}   tours found in {wins} cases')
        assert tested == (5 if v == 2 else 10) * 3**6 and wins == 0
