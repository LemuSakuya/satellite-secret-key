"""Auxiliary status tables and finite-depth certified savings.

The affine forms are evaluated over integers. All lower endpoints use
units of 2^-128. The first slope bound comes from the running minimum
per error. Then we improve it on a 1024-cell grid. The separate
Bernstein step uses a finer 4096-cell grid.
"""

from functools import lru_cache
from math import comb
from arithmetic import F, LN2, S, ceildiv, h, small_lg, box

N, G, TERMS, D = 256, 4096, 32, 20
GRID, EXTRA_DEPTH = 1024, 3


@lru_cache(None)
def coefficients(n):
    """Integer linear forms in 1, e0, e1, L2,...,Ln, totaled by error weight."""
    C = [tuple(comb(j, k) for k in range(j + 1)) for j in range(n + 1)]
    size = n + 2
    zero = (0,) * size
    H = [[zero], [zero, zero]]
    U = [
        [zero],
        [
            tuple(-int(j == 1) for j in range(size)),
            tuple(-int(j == 2) for j in range(size)),
        ],
    ]
    for m in range(2, n + 1):
        i = m // 2
        k = m - i
        split_credit = h(F(i, m)).l
        hp = []
        up = []
        for w in range(m + 1):
            if w % 2 == 0:
                x = H[m - 1][w] if w < m else zero
                y = H[m - 1][w - 1] if w else zero
                a = tuple(t + u for t, u in zip(x, y, strict=True))
                b = list(a)
                b[0] -= C[m][w] * S
                if not w:
                    b[m + 1] += 1
            else:
                a = [0] * size
                b = [0] * size
                a[0] = b[0] = C[m][w] * split_credit
                for j in range(max(0, w - k), min(i, w) + 1):
                    x = C[k][w - j]
                    y = C[i][j]
                    for t in range(size):
                        d = x * U[i][j][t]
                        a[t] += d + y * H[k][w - j][t]
                        b[t] += d + y * U[k][w - j][t]
            hp.append(tuple(a))
            up.append(tuple(b))
        H.append(hp)
        U.append(up)

    def sparse(table):
        return tuple(
            tuple(tuple((j, x) for j, x in enumerate(row) if x) for row in level)
            for level in table
        )

    return C, sparse(H), sparse(U)


def deficits(Z, n):
    """Lower endpoints for XOR entropy deficits on clean positions."""
    out = [0] * (n + 1)
    for l, z in enumerate(Z, 1):
        u = S
        for j in range(1, n + 1):
            u = u * z // S
            if not u:
                break
            out[j] += u // (2 * l * (2 * l - 1))
    return [u * S // LN2.u for u in out]


@lru_cache(None)
def calls(N):
    """Counts [m][w] of error-one singleton calls from size m at total weight w."""
    C = [tuple(comb(j, w) for w in range(j + 1)) for j in range(N + 1)]
    A = [None, [[0] * 2 for _ in range(2)]]
    for n in range(2, N + 1):
        i = n // 2
        k = n - i
        table = [[0] * (n + 1) for _ in range(n + 1)]
        for w in range(2, n + 1):
            if w % 2 == 0:
                for m in range(2, n):
                    table[m][w] = A[n - 1][m][w - 1] + (A[n - 1][m][w] if w < n else 0)
                table[n][w] = C[n - 1][w - 1]
            else:
                for j in range(max(0, w - k), min(i, w) + 1):
                    for m in range(2, i + 1):
                        table[m][w] += A[i][m][j] * C[k][w - j]
                    for m in range(2, k + 1):
                        table[m][w] += A[k][m][w - j] * C[i][j]
            assert sum(row[w] for row in table) == (w // 2) * C[n][w]
        A.append(table)
    return A[N]


@lru_cache(None)
def transitions(j, N):
    """Lower bounds on the error counts per incoming error in one grid interval."""
    A = calls(N)
    x = GRID - 2 * j
    denominator = N * GRID ** (N - 1)
    result = {}
    a = [
        min(
            j ** (w - 1) * (GRID - j) ** (N - w),
            (j - 1) ** (w - 1) * (GRID - j + 1) ** (N - w),
        )
        for w in range(2, N + 1)
    ]
    for m in range(2, N + 1):
        num = j * GRID * (GRID ** (m - 1) - x ** (m - 1))
        den = GRID**m + x**m
        k = (num + den - 1) // den
        assert 1 <= k <= j
        value = sum(v * t for v, t in zip(a, A[m][2:], strict=True))
        result[k] = result.get(k, 0) + value
    return tuple((k, v * S // denominator) for k, v in result.items() if k < j)


def improve(p, N, slope):
    top = min(GRID // 2, (p.numerator * GRID + p.denominator - 1) // p.denominator)
    old = [0] + [slope(j) for j in range(1, top + 1)]
    assert all(x >= y for x, y in zip(old[1:], old[2:]))
    prev = old
    for _ in range(EXTRA_DEPTH):
        current = [0]
        for j in range(1, top + 1):
            if old[j] <= 0:
                current.append(0)
                continue
            better = (
                old[j] + sum(w * (prev[k] - old[j]) for k, w in transitions(j, N)) // S
            )
            if j > 1:
                better = min(current[j - 1], better)
            assert better >= old[j]
            current.append(better)
        prev = current
    return prev


def log_upper(x):
    """Upper endpoint of S*log2(x) for positive integer x."""
    k = x.bit_length() - 1
    j = (x << 10) >> k
    rem = ceildiv(((x << 10) - (j << k)) * S, j << k)
    a = rem - rem * rem // (2 * S) + ceildiv(rem**3, 3 * S * S)
    return k * S + small_lg(j).u + ceildiv(a * S, LN2.l)


def entropy(p):
    x = max(p.u, S - p.l)
    return entropy_at(x)


@lru_cache(262144)
def entropy_at(x):
    assert 0 < x <= S
    if x == S:
        return 0
    return 128 * S - ceildiv(x * log_upper(x) + (S - x) * log_upper(S - x), S)


@lru_cache(2049)
def weights(j):
    assert 0 < j <= G // 2
    v = tuple(comb(N, w) * j**w * (G - j) ** (N - w) for w in range(1, N + 1))
    return v, sum(a * ((w + 1) // 2) for w, a in enumerate(v, 1))


def minorant(e0, e1, L):
    return _minorant(e0, e1, tuple(L), N)


@lru_cache(4096)
def _minorant(e0, e1, L, limit):
    C, H, _ = coefficients(N)
    params = (1, e0, e1) + L[2:]
    out = []
    current = 4 * S
    for w in range(1, limit + 1):
        d = (w + 1) // 2
        v = sum(x * params[j] for j, x in H[N][w])
        current = min(current, v // (C[N][w] * d))
        out.append(d * current)
    return tuple(out)


def cutoff(q):
    return min(G // 2, ceildiv(q.u * G, S))


# A short exact comparison for the floor of a positive weighted sum.
# If the enclosing integer floors disagree, evaluate the full sum.
SLOPE_SHIFT = 184


@lru_cache(2049)
def reduced_weights(j):
    a, b = weights(j)
    u = tuple((x << SLOPE_SHIFT) // b for x in a)
    last = max(i + 1 for i, c in enumerate(u) if c)
    return u[:last]


@lru_cache(None)
def coarse_error():
    counts, table, _ = coefficients(N)
    bound = 4 * S
    for w in range(1, N + 1):
        t = sum(abs(v) * (S if k else 1) for k, v in table[N][w])
        bound = max(bound, ceildiv(t, counts[N][w]))
    return bound * N * N


def floor_slope(x):
    return max(0, x - (x >> D) - 1)


def quick_floor(j, t):
    weights0 = reduced_weights(j)
    value = sum(v * y for v, y in zip(t, weights0))
    err = coarse_error()
    lo = (value - err) >> SLOPE_SHIFT
    if lo == (value + err) >> SLOPE_SHIFT:
        return floor_slope(lo)
    return None


@lru_cache(8192)
def unit_slope(j, t):
    fast = quick_floor(j, t)
    if fast is not None:
        return fast
    a, b = weights(j)
    return floor_slope(sum(v * y for v, y in zip(t, a, strict=True)) // b)


def improved_slope(j, e0, e1, L):
    assert 0 <= e0 <= S and 0 <= e1 <= S and 0 <= min(L) and max(L) <= S
    t = _minorant(e0, e1, tuple(L), len(reduced_weights(j)))
    fast = quick_floor(j, t)
    if fast is not None:
        return fast
    return unit_slope(j, minorant(e0, e1, L))


def upgraded(Z0, Z1, L, e1, y0, y1):
    """Retain the initial XOR of a directly known even parent."""
    vals = []
    for Z, y, old in ((Z0, y0, L[1]), (Z1, y1, S - e1)):
        add = sum(
            ((S - a) * b // S) // (2 * l * (2 * l - 1))
            for l, (a, b) in enumerate(zip(Z, y), 1)
        )
        vals.append(min(S, old + add * S // LN2.u))
    x = Z0[0]
    y = y0[0]
    if x < S:
        m = x + (S - x) * (S - x) * y // (S * S - x * y)
    else:
        m = x
    # For each j, the deficit is at least the old one, the jth power
    # of the new one-position deficit and the new Jensen series.
    updated = []
    power = S
    for z in Z0[:TERMS]:
        power = power * m // S
        updated.append(max(z, power))
    R = deficits(updated, N // 2)
    v = S
    for j in range(1, len(R)):
        v = v * vals[0] // S
        R[j] = max(R[j], L[j], v)
    return S - vals[0], S - vals[1], R


def combine(q, x, y):
    """Lower endpoint for q*x + (1-q)*y in fixed units."""
    return y + ((q.l if x >= y else q.u) * (x - y)) // S


def primary(p, Z0, Z1, bonus=None):
    if not 0 < p < F(1, 2):
        return 0, 0, "none"
    L = deficits(Z0, N)
    e0 = S - L[1]
    e1 = S - deficits(Z1, 1)[1]
    profile = minorant(e0, e1, L)
    improved_grid = improve(p, N, lambda j: unit_slope(j * (G // GRID), profile))
    q = box(p)
    P = [box(1)]
    W = [box(1)]
    for m in range(1, N + 1):
        P.append(P[-1] * (1 - q) + (1 - P[-1]) * q)
        W.append(W[-1] * (1 - q))
    Q = [1 - x for x in P]
    U0 = [0, -e0]
    U1 = [0, -e1]
    H0 = [0, 0]
    H1 = [0, 0]
    z0 = Z0[:TERMS]
    z1 = Z1[:TERMS]
    R0 = [None, z0]
    R1 = [None, z1]
    # Conditional moments for the XOR of m-1 siblings under each status.
    y0, y1 = z0, z1
    best = (0, 0, "SW")
    for m in range(2, N + 1):
        r = q * Q[m - 1] / P[m]
        t = q * P[m - 1] / Q[m]
        c = cutoff(r)
        k = min(len(improved_grid) - 1, ceildiv(r.u * GRID, S))
        base = max(unit_slope(c, profile), improved_grid[k])
        extra = base
        if bonus is not None:
            increase = bonus(
                m, q, P, Q, W, L, e1, Z0, Z1, profile, improved_grid, R0, R1
            )
        elif m <= 8:
            improved = minorant(*upgraded(Z0, Z1, L, e1, y0, y1))
            extra = max(base, unit_slope(c, improved))
            a, b = y0, y1
            y0 = [
                combine(r, w * y // S, v * x // S)
                for x, y, v, w in zip(a, b, z0, z1, strict=True)
            ]
            y1 = [
                combine(t, v * x // S, w * y // S)
                for x, y, v, w in zip(a, b, z1, z0, strict=True)
            ]
        if bonus is None:
            increase = (extra * r.l) // S - (base * r.l) // S
        common = combine(r, H1[-1], H0[-1])
        H0.append(common + base * r.l // S)
        u = [
            combine(r, w * y // S, v * x // S)
            for x, y, v, w in zip(R0[-1], R1[-1], z0, z1, strict=True)
        ]
        R0.append(u)
        credited = (
            sum(v // (2 * j * (2 * j - 1)) for j, v in enumerate(u, 1)) * S // LN2.u
        )
        clean = (W[m] / P[m]).l * L[m] // S
        U0.append(H0[-1] + increase - S + max(credited, clean))
        options = range(1, m) if m <= 14 else range(m // 2 - 2, m // 2 + 2)
        hidden_choice = direct_choice = None
        for i in options:
            k = m - i
            t = P[i] * Q[k] / Q[m]
            credit = entropy(t)
            x = credit + combine(t, U0[i] + H1[k], U1[i] + H0[k])
            y = credit + combine(t, U0[i] + U1[k], U1[i] + U0[k])
            if hidden_choice is None or x > hidden_choice[0]:
                hidden_choice = x, i
            if direct_choice is None or y > direct_choice[0]:
                direct_choice = y, i
        H1.append(hidden_choice[0])
        U1.append(direct_choice[0])
        i = hidden_choice[1]
        k = m - i
        t = P[i] * Q[k] / Q[m]
        R1.append([combine(t, x, y) for x, y in zip(R1[k], R0[k], strict=True)])
        hidden = combine(P[m], H0[m], H1[m])
        direct = entropy(Q[m]) + combine(P[m], U0[m], U1[m])
        best = max(best, (hidden // m, m, "H"), (direct // m, m, "U"))
    return best


def increase(n, p, P, Q, W, L, e1, Z0, Z1, profile, grid, R0, R1):
    if n > 16:
        return 0
    total = 0
    z0 = Z0[:TERMS]
    for j in range(min(3, n - 1)):
        m = n - j
        prior = p * Q[m - 1] / P[m]
        idx = cutoff(prior)
        k = min(len(grid) - 1, ceildiv(prior.u * GRID, S))
        old = max(unit_slope(idx, profile), grid[k])

        def probe(t):
            return [x * y**j // (S**j) for x, y in zip(t, z0, strict=True)]

        y0 = probe(R0[m - 1])
        y1 = probe(R1[m - 1])
        better = improved_slope(idx, *upgraded(Z0, Z1, L, e1, y0, y1))
        if better > old:
            total += (W[j] * p * Q[m - 1] / P[n]).l * (better - old) // S
    return total


@lru_cache(1024)
def benefit(p, Z0, Z1):
    return primary(p, Z0, Z1, bonus=increase)
