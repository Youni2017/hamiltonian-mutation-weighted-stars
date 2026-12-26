# Hamiltonian mutation distance on weighted stars
# Zihan Chen | University of Pennsylvania
"""Compare Table 1 with the pre-existing piecewise witness formula."""
from profile_star import profile

def table(n):
    m = (n + 2) // 4
    D, H, t = {
        -2: (3*m+1, 2*m,   2*m-3),
        -1: (3*m+1, 2*m+1, 2*m-3),
         0: (3*m+1, 2*m+1, 2*m-2),
         1: (3*m+2, 2*m+1, 2*m-1),
    }[n - 4*m]
    if n == 10:
        D = 9
    return D, H, {7: 2, 11: 4}.get(n, t)

def main():
    count = 0
    for n in range(7, 501):
        D, H, t = table(n)
        values = []
        for p in range((n-1)//2 + 1):
            length = max(D-p, H+int(p < t))
            assert length == profile(n, p), (n, p, length, profile(n, p))
            assert (length == H) == (p >= t)
            values.append(length)
            count += 1
        assert (values[0], min(values), values.index(H)) == (D, H, t)
        if n in (7, 10, 11, 42):
            print(n, values)
    print('Formula and threshold agree for', count, '(n,p) pairs, 7 <= n <= 500.')

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    main()
