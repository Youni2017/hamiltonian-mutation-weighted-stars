# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Direct finite tests of Theorem 6.1 and the enlarged classes in Corollary 6.4.

Leaves 1 and 2 are held out. All orientations of the remaining leaves
and all words of length 0 to 6 on the other vertices are considered.
Mutate arrow counts, compute reachability of tours by subset DP, then
check all omitted opposite pairs. No use of the distance formula.
"""
from itertools import product
from collections import Counter

def pivot(B, k):
    H = [r[:] for r in B]
    for i in range(len(B)):
        if B[i][k] > 0:
            for j, w in enumerate(B[k]):
                if w > 0:
                    change = B[i][k]*w
                    H[i][j] += change
                    H[j][i] -= change
        H[i][k], H[k][i] = -B[i][k], -B[k][i]
    return H

def tour(B):
    # A layer records the possible (set, last vertex) pairs starting at 0.
    states = {(1, 0)}
    for _ in range(len(B)-1):
        states = {(s | (1 << j), j) for s, i in states for j, w in enumerate(B[i])
                  if w > 0 and not (s & (1 << j))}
        if not states:
            return False
    return any(B[i][0] > 0 for _, i in states)

def check_graph(B, weights, signs, used, counts):
    n = len(B)
    counts['words'] += 1
    if not tour(B):
        return
    counts['tours'] += 1
    incoming = {i for i in range(1, n) if signs[i] > 0 and i not in used}
    outgoing = {i for i in range(1, n) if signs[i] < 0 and i not in used}
    for i, j in product(incoming, outgoing):
        assert B[i][j] == weights[i] * weights[j]
        # A negative-negative product encodes the opposite direction.
        assert all(B[i][k]*B[k][j] <= 0 for k in range(n))
        counts['pairs'] += 1
    def proportional(i, j):
        pivot = next(k for k, w in enumerate(B[i]) if w)
        x, y = B[i][pivot], B[j][pivot]
        return x*y > 0 and all(u*y == v*x for u, v in zip(B[i], B[j]))
    U = {j for j in range(n) if proportional(1, j)}
    V = {j for j in range(n) if proportional(2, j)}
    assert incoming <= U and outgoing <= V and U.isdisjoint(V)
    if U != incoming or V != outgoing:
        counts['enlarged'] += 1
    assert n >= 2*(len(U)+len(V)) + abs(len(U)-len(V))

def run(n):
    labels = (0, *range(3, n))
    counts = Counter()
    for weights in ([0]+[1]*(n-1), [0]+[1+(j%3) for j in range(1, n)]):
        for tail in product((-1, 1), repeat=n-3):
            signs = (0, 1, -1, *tail)
            initial = [[0]*n for _ in range(n)]
            for i in range(1, n):
                initial[i][0] = signs[i]*weights[i]
                initial[0][i] = -initial[i][0]
            def walk(B, used, left):
                check_graph(B, weights, signs, used, counts)
                if left:
                    for k in labels:
                        walk(pivot(B, k), used | {k}, left-1)
            walk(initial, set(), 6)
    assert counts['words'] == 2**(n-2)*sum((n-2)**d for d in range(7))
    return counts

def controls():
    # Two cancelling pairs consume labels 3,4. Their rows are positive
    # copies at the endpoint, so both enlarged classes must be detected.
    w = [0, 1, 2, 3, 4, 1, 2, 1, 2]
    signs = (0, 1, -1, 1, -1, 1, 1, -1, -1)
    B = [[0]*9 for _ in range(9)]
    for i in range(1, 9):
        B[i][0] = signs[i]*w[i]
        B[0][i] = -B[i][0]
    word = (3, 3, 4, 4, 0, 5, 6, 7, 8)
    for k in word:
        B = pivot(B, k)
    c = Counter()
    check_graph(B, w, signs, set(word), c)
    assert c['enlarged'] == 1 and c['pairs'] == 1
    # Dropping the two-step hypothesis breaks the bound. Blow up each
    # vertex of a directed triangle to three identical vertices.
    T = [[(0, 1, -1)[(j//3-i//3)%3] for j in range(9)] for i in range(9)]
    assert tour(T) and T[0] == T[1] == T[2] and T[3] == T[4] == T[5]
    assert T[0][3] == T[3][6] == T[6][0] == 1 and len(T) < 2*(3+3)
    print("Both order-nine controls passed.")

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    controls()
    total = Counter()
    for n in range(4, 8):
        row = run(n)
        total.update(row)
        print(n, dict(row), flush=True)
    print("Total", dict(total))
