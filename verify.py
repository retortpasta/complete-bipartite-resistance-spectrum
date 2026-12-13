"""Check finite illustrations of the complete bipartite resistance theorem."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def invert(matrix):
    """Gauss-Jordan elimination with exact rational entries."""
    size = len(matrix)
    aug = [[Q(entry) for entry in row] + [Q(i == j) for j in range(size)]
           for i, row in enumerate(matrix)]
    for col in range(size):
        pivot = next(i for i in range(col, size) if aug[i][col])
        aug[col], aug[pivot] = aug[pivot], aug[col]
        scale = aug[col][col]
        aug[col] = [x / scale for x in aug[col]]
        for i in range(size):
            if i != col and (factor := aug[i][col]):
                aug[i] = [x - factor * y for x, y in zip(aug[i], aug[col])]
    return [row[size:] for row in aug]


def check_network(m, n):
    size = m + n
    lap = [[0] * size for _ in range(size)]
    for u in range(n):
        for v in range(n, size):
            lap[u][u] += 1
            lap[v][v] += 1
            lap[u][v] = lap[v][u] = -1
    ground = [row[:-1] for row in lap[:-1]]
    green = [row + [Q(0)] for row in invert(ground)] + [[Q(0)] * size]
    res = [[green[u][u] + green[v][v] - 2 * green[u][v]
            for v in range(size)] for u in range(size)]
    a, b, c = Q(2, m), Q(size - 1, n * m), Q(2, n)
    target = Counter()
    for value, mult in ((a, comb(n, 2)), (b, n * m), (c, comb(m, 2))):
        target[value] += mult
    pairs = list(combinations(range(size), 2))
    assert Counter(res[u][v] for u, v in pairs) == +target
    for u, v in pairs:
        identity = lap[u][u] * res[u][v]
        identity += sum(res[u][x] - res[v][x] for x in range(size)
                        if lap[u][x] == -1)
        assert identity == 2

    # Recover the grounded Green matrix from the labeled resistances.
    from_res = [[(res[u][-1] + res[v][-1] - res[u][v]) / 2
                 for v in range(size - 1)] for u in range(size - 1)]
    assert invert(from_res) == ground


def check_threshold():
    for n in range(3, 101):
        for m in range(n + 2, 4 * n + 1):
            size = m + n
            a, b = Q(2, m), Q(size - 1, m * n)
            gap = (b - 4 * a + Q(36, 6 * size - 2 * n + 2)) * (m * n * (3 * m + 2 * n + 1))
            assert gap == 3*m*m - m*n - 2*m - 14*n*n - 9*n - 1
            assert (gap > 0) == (3*m >= 7*n + 4)
            if gap > 0:
                assert m > 2 * n
                assert (m - n) * (m - n - 1) > 2 * n
                assert (2 * n) % (m - n + 1) or m == 3 * n - 1


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O.')
    check_threshold()
    for pair in [(1, 1), (5, 1), (3, 3), (5, 4), (6, 2), (5, 3), (6, 4),
                 (7, 5), (7, 4), (8, 4), (9, 3), (10, 3), (11, 4), (13, 5), (14, 5), (18, 6)]:
        check_network(*pair)
    print('Exact resistance, local-rule, reconstruction, and threshold checks passed.')
