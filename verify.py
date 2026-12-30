#!/usr/bin/env python3
"""Deterministic finite-field checks. Python stdlib only. Run with assertions enabled."""

import sys
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement
from math import comb as C


@lru_cache(None)
def field(p, r=1):
    """First primitive monic relation in base-p encoding. Elements are F_p vectors."""
    N = p**r

    def add(x, y):
        z = 0
        for i in range(r):
            z += ((x + y) % p) * p**i
            x, y = x // p, y // p
        return z

    plus = [[add(x, y) for y in range(N)] for x in range(N)]
    neg = [row.index(0) for row in plus]
    for b in range(1, N):
        # t^r = b. Transitive multiplication by t proves this quotient a field.
        exp = []
        x = 1
        red = [0]
        for j in range(1, p):
            red.append(plus[red[-1]][b])
        while x and x not in exp:
            exp.append(x)
            a, y = divmod(x * p, N)
            x = plus[y][red[a]]
        if x == 1 and len(exp) == N - 1:
            break
    else:
        raise AssertionError((p, r))
    mul = [[0] * N for _ in range(N)]
    for i, x in enumerate(exp):
        for j, y in enumerate(exp):
            mul[x][y] = exp[(i + j) % (N - 1)]
    inv = [0] + [row.index(1) for row in mul[1:]]
    return plus, neg, mul, inv, exp, b


def gauss(cols, F):
    """Sparse column echelon form over F, including an XOR path over the prime field F2."""
    plus, neg, mul, inv, _, _ = F
    piv = {}
    if len(plus) == 2:
        for v in cols:
            x = sum(1 << j for j in v if v[j])
            while x:
                a = x.bit_length()
                if a not in piv:
                    piv[a] = x
                    break
                x ^= piv[a]
        return len(piv)
    for x in cols:
        while x:
            a = max(x)
            if a not in piv:
                m = mul[inv[x[a]]]
                piv[a] = tuple((i, m[u]) for i, u in x.items())
                break
            m = mul[neg[x[a]]]
            for i, u in piv[a]:
                z = plus[x.get(i, 0)][m[u]]
                if z:
                    x[i] = z
                else:
                    del x[i]
    return len(piv)


def blocks(d, e):
    # W basis of weights 1..2d-1. The Koszul target has weights 0..(e+2)d.
    pairs = defaultdict(list)
    for i, j in combinations(range(d + 1), 2):
        pairs[i + j].append((i, j))
    B = defaultdict(list)
    for a in combinations_with_replacement(range(d + 1), e):
        for s in pairs:
            w = sum(a) + s
            if 2 * w <= (e + 2) * d:
                B[w].append((a, s))
    for w in sorted(B):
        names = set()
        data = []
        for a, s in B[w]:
            v = []
            for i, j in pairs[s]:
                left = (i, tuple(sorted(a + (j,))))
                right = (j, tuple(sorted(a + (i,))))
                names.update((left, right))
                v.append((left, right, i, j))
            data.append(v)
        ids = {x: i for i, x in enumerate(sorted(names))}
        yield (
            w,
            1 if 2 * w == (e + 2) * d else 2,
            [[(ids[x], ids[y], i, j) for x, y, i, j in v] for v in data],
        )


def coeffs(p, d, model, F):
    plus, neg, _, _, exp, _ = F
    if model == "N":
        # Weights (rho^j - rho^i) instead of the common divided difference.
        assert len(exp) > d
        return {
            (i, j): plus[exp[j]][neg[exp[i]]] for i, j in combinations(range(d + 1), 2)
        }
    if model == "T":
        return {(i, j): (j - i) % p for i, j in combinations(range(d + 1), 2)}
    assert model == "R"
    # (xy)^i (y^(j-i)-x^(j-i))/(y-x) mod (x+y)^2.
    return {
        (i, j): ((-1) ** ((j - i - 1) // 2) * (1 if (j - i) % 2 else (j - i) // 2)) % p
        for i, j in combinations(range(d + 1), 2)
    }


def matrix(data, c, neg):
    cols = []
    for v in data:
        x = {}
        for a, b, i, j in v:
            u = c[i, j]
            if u:
                x[a], x[b] = u, neg[u]
        cols.append(x)
    cols.sort(key=lambda x: (len(x), max(x, default=-1)))
    return cols


def dimensions(g, p, model, r=1, verbose=False):
    h = g // 2
    d, e = h + 1, g - 2 - h
    F = field(p, r)
    c = coeffs(p, d, model, F)
    size = rank = 0
    for w, m, data in blocks(d, e):
        cols = matrix(data, c, F[1])
        v = gauss(cols, F)
        rank += m * v
        size += m * len(data)
        if verbose:
            print(w, len(cols), v, flush=True)
    assert size == (2 * d - 1) * C(g - 1, e)
    return size - rank


def original_surface(g, p, model, F):
    """Uncompressed linear strand from products of coordinates on the ruling."""
    plus, neg, _, _, ex, _ = F
    h = g // 2

    def zprod(i, j):
        if model == "N":
            return 1, plus[ex[i]][ex[j]]  # the B^2 coordinate follows
        if model == "T":
            return 1, i * j % p  # the AB coordinate follows
        a, b = i // 2, j // 2
        if i % 2 == j % 2:
            return (0, 1) if i % 2 else (1, 0)  # constant
        return 1, (a if i % 2 == 0 else b) % p, (a if i % 2 else b) % p

    # For even index sum in the ribbon, the omitted uXY coefficient is
    # determined by the two constants and the weight.
    V = range(g + 1)
    data = defaultdict(list)
    for a in combinations(V, h):
        for b in V:
            w = sum(a) + b
            if 2 * w <= (h + 1) * g:
                data[w].append((a, b))
    rank = 0
    for w, B in data.items():
        ids = {}
        cols = []
        for a, b in B:
            x = {}
            for j, i in enumerate(a):
                for t, c in enumerate(zprod(i, b)):
                    if c:
                        key = (a[:j] + a[j + 1 :], t)
                        x[ids.setdefault(key, len(ids))] = neg[c] if j % 2 else c
            cols.append(x)
        cols.sort(key=lambda x: (len(x), max(x, default=-1)))
        rank += (1 if 2 * w == (h + 1) * g else 2) * gauss(cols, F)
    return (g + 1) * C(g + 1, h) - C(g + 1, h + 1) - rank


def original_nodes(g, F):
    """Koszul matrix on dz/((z-a_j)(z-b_j)) using Laurent principal parts."""
    add, neg, mul, inv, ex, _ = F
    h = g // 2
    pts = ex[: 2 * g]
    assert len(set(pts)) == 2 * g

    def sub(x, y):
        return add[x][neg[y]]

    def prod(i, j):
        # Squares have their own double pole. For mixed terms keep four residues.
        if i == j:
            return [(2 * g + i, 1)]
        entries = []
        for u, v in ((i, j), (j, i)):
            for e in range(2):
                x = pts[2 * u + e]
                d = mul[sub(x, pts[2 * u + 1 - e])][
                    mul[sub(x, pts[2 * v])][sub(x, pts[2 * v + 1])]
                ]
                entries.append((2 * u + e, inv[d]))
        return entries

    P = [[prod(i, j) for i in range(g)] for j in range(g)]
    # Eliminate all pairs with b in the wedge via the private double poles.
    ids = {}
    cols = []
    for a in combinations(range(g), h):
        for b in range(g):
            if b in a:
                continue
            x = {}
            for j, i in enumerate(a):
                for t, c in P[i][b]:
                    key = (a[:j] + a[j + 1 :], t)
                    x[ids.setdefault(key, len(ids))] = neg[c] if j % 2 else c
            cols.append(x)
    return len(cols) - C(g, h + 1) - gauss(cols, F)


def valuation(n, p):
    k = 0
    assert n > 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def digit_good(q, p):
    r = q + 1
    while r % p == 0:
        r //= p
    return r < p


def row_exponent(q, p):
    k = q + 1
    b = k // (p ** valuation(k, p))
    exponent = 0
    while b >= p:
        b //= p
        exponent += 1
    return exponent


def heights(q):
    for j in range(1, q // 2 + 1):
        v = (q - 2 * j + 1) * C(2 * j, j - 1) * C(2 * q + 2 - 2 * j, q - j)
        assert v % (q + 2) == 0
        yield v // (q + 2)


def det_length(q, p):
    return sum(
        v * (valuation(q - j + 1, p) - valuation(j, p))
        for j, v in enumerate(heights(q), 1)
    )


def check_geometry_numbers():
    """Finite checks of dimensions and inequalities used in Sections 2 to 6."""
    for q in range(81):
        n, g, h = q + 3, 2 * q + 3, q + 1
        assert (2 * n - 3) * C(n + q - 1, q) == (
            n * C(n + q, q + 1) - C(n + q + 1, q + 2)
        )
        for released in range(q + 2):
            degree = q + 2 - released
            assert g - released > 2 * degree - 2
        for genus in (g, g + 1):
            # Strand in internal degree h+1 for the odd genus.
            # For the even genus this is the last allowed linear position.
            terms = [1, genus] + [(2 * j - 1) * (genus - 1) for j in range(2, h + 2)]
            diff = sum(
                (-1) ** (j + 1) * C(genus, h + 1 - j) * t for j, t in enumerate(terms)
            )
            d = (
                (2 * h + 1) * C(genus - 1, h + 1)
                - (h + 2) * C(genus, h + 1)
                + C(genus + 1, h + 1)
            )
            assert diff == d and (diff == 0) == (genus == g)
        for gon in range(3, h + 2):
            u = h + gon - 1
            pairs = u - 2 * gon + 3
            assert u + pairs == g and u >= 2 * gon - 2
            for kept in range(pairs + 1):
                deg = h + 1 - (pairs - kept)
                assert deg == gon + kept - 1 and deg <= u - 1
                assert (deg - gon) + kept < 2 * kept
    for thickness in range(1, 82):
        # Determinant recurrence of a chain and the residues modulo thickness.
        left, mid = 0, 1
        for i in range(1, thickness):
            left, mid = mid, 2 * mid - left
            assert (i - 1 - 2 * i + ((i + 1) % thickness)) % thickness == 0
        assert mid == thickness


def check_coefficients():
    for q in range(81):
        n = q + 3

        def sym(t, n=n):
            return 0 if t < 0 else C(t + n - 1, n - 1)

        def dim(a, t):
            return sym(a + t) * sym(t) - sym(a + t + 1) * sym(t - 1)

        B = list(heights(q)) + [0]
        for j, v in enumerate(B[:-1], 1):
            a = q - 2 * j
            assert v > B[j]
            assert v == sum(
                (-1) ** h * C(2 * n - 3, h) * dim(a, j - 1 - h) for h in range(j)
            )
        for p in [
            2,
            3,
            5,
            7,
            11,
            13,
            17,
            19,
            23,
            29,
            31,
            37,
            41,
            43,
            47,
            53,
            59,
            61,
            67,
            71,
            73,
            79,
            83,
        ]:
            A = [valuation(C(q, j), p) for j in range(1, len(B))]
            assert max(A, default=0) == row_exponent(q, p)
            val = det_length(q, p)
            assert val == sum(x * (b - c) for x, b, c in zip(A, B, B[1:]))
            assert (
                (val == 0) == digit_good(q, p) == all(C(q, i) % p for i in range(q + 1))
            )
            if p == q:
                assert val == C(2 * p, p - 2)
    for k in range(2, 42):
        for p in [2, 3, 5, 7]:
            assert all(digit_good(q, p) for q in range(p))
            assert digit_good(p**k - 1, p) and not digit_good(p**k, p)


def lifted_test(q, p, r, N=5, direct=False):
    """Independent determinant length by restriction of scalars over Z/p^N.
    Each pivot mod p implements Gaussian elimination. The residual is divided
    by p for the next layer. The full residual must disappear before precision N.
    """
    d = q + 2
    _, _, _, _, ex, b = field(p, r)
    assert len(ex) > d
    M = p**N
    # rho^r = sum relation[i] rho^i, with ordinary integer lifts of digits
    relation = [(b // (p**i)) % p for i in range(r)]
    E = [[1] + [0] * (r - 1)]
    g = 2 * q + 3
    for _ in range(r + g):
        x = E[-1]
        E.append([((x[i - 1] if i else 0) + relation[i] * x[-1]) % M for i in range(r)])

    def elementary(A):
        mod = M
        ret = []
        while A:
            assert mod > 1, "increase lifting precision"
            piv = {}
            residual = []
            for v in A:
                # New pivots have zero entries in every earlier pivot row.
                for k, row in piv.items():
                    x = v.get(k, 0)
                    if x:
                        for i, y in row.items():
                            z = (v.get(i, 0) - x * y) % mod
                            if z:
                                v[i] = z
                            else:
                                v.pop(i, None)
                k = next((i for i, x in v.items() if x % p), None)
                if k is None:
                    residual.append(v)
                else:
                    c = pow(v[k], -1, mod)
                    piv[k] = {i: x * c % mod for i, x in v.items()}
            # A column set aside earlier may contain later pivot coordinates.
            for v in residual:
                for k, row in piv.items():
                    x = v.get(k, 0)
                    if x:
                        for i, y in row.items():
                            z = (v.get(i, 0) - x * y) % mod
                            if z:
                                v[i] = z
                            else:
                                v.pop(i, None)
                assert all(x % p == 0 for x in v.values())
            ret.append(len(residual))
            A = [{i: x // p for i, x in v.items()} for v in residual]
            mod //= p
        return ret

    totals = [0] * N
    if direct:
        # Compute the positive layers a second way, from the ruled surface
        # before Hermite reciprocity. Omit one column per exterior boundary.
        h = q + 1
        weights = defaultdict(list)
        V = range(g + 1)
        for a in combinations(V, h):
            for last in V:
                w = sum(a) + last
                if last <= a[-1] and 2 * w <= g * (h + 1):
                    weights[w].append((a, last))
        size = 0
        for w, block in sorted(weights.items()):
            ids, A = {}, []
            mult = 2 if 2 * w < g * (h + 1) else 1
            size += mult * len(block)
            for a, last in block:
                for k in range(r):
                    x = {}
                    for j, i in enumerate(a):
                        key = a[:j] + a[j + 1 :]
                        base = 2 * r * ids.setdefault(key, len(ids))
                        sign = (-1) ** j
                        x[base + k] = sign % M
                        for t, (u, v) in enumerate(zip(E[i + k], E[last + k])):
                            z = (sign * (u + v)) % M
                            if z:
                                x[base + r + t] = z
                    A.append(x)
            A.sort(key=len)
            for j, count in enumerate(elementary(A)):
                assert count % r == 0
                totals[j] += mult * (count // r)
        assert size == (g + 1) * C(g + 1, h) - C(g + 1, h + 1)
        return totals

    for _, mult, data in blocks(d, q):
        # Keep the rectangular target. Its ambient cokernel outside ker(mu)
        # is free, hence contributes no positive elementary divisors.
        A = []
        for v in data:
            for k in range(r):
                x = {}
                for a, b, i, j in v:
                    for t, (u, w) in enumerate(zip(E[j + k], E[i + k])):
                        if (u - w) % M:
                            x[a * r + t] = (u - w) % M
                            x[b * r + t] = (w - u) % M
                A.append(x)
        A.sort(key=len)
        for j, count in enumerate(elementary(A)):
            assert count % r == 0
            totals[j] += mult * (count // r)
    assert sum(totals) == det_length(q, p), (q, p, totals, det_length(q, p))
    return totals


# Columns correspond to characteristics 2,3,5,7. Rows start at g=5.
TABLE = {
    "N": [
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (1, 0, 0, 0),
        (0, 0, 0, 0),
        (0, 6, 0, 0),
        (0, 1, 0, 0),
        (28, 10, 0, 0),
        (7, 0, 0, 0),
        (64, 0, 120, 0),
        (15, 0, 36, 0),
        (315, 390, 315, 0),
    ],
    "T": [
        (8, 2, 0, 0),
        (15, 3, 0, 0),
        (45, 15, 0, 0),
        (84, 24, 0, 0),
        (224, 84, 4, 0),
        (420, 140, 5, 0),
        (1050, 420, 35, 0),
        (1980, 720, 48, 0),
        (4752, 1980, 274, 6),
        (9009, 3465, 315, 7),
        (21021, 9009, 1245, 63),
    ],
    "R": [
        (0, 0, 0, 0),
        (0, 0, 0, 0),
        (3, 0, 0, 0),
        (4, 0, 0, 0),
        (24, 6, 0, 0),
        (35, 1, 0, 0),
        (140, 14, 0, 0),
        (216, 6, 0, 0),
        (720, 48, 120, 0),
        (1155, 63, 36, 0),
        (3465, 642, 315, 0),
    ],
}
FIELDS = [(2, 5, 5), (3, 4, 4), (5, 3, 7), (7, 2, 11)]


def hilbert_W(d, e, p, r):
    F = field(p, r)
    c = coeffs(p, d, "N", F)
    rank = sum(m * gauss(matrix(data, c, F[1]), F) for w, m, data in blocks(d, e))
    return (d + 1) * C(d + e + 1, d) - C(d + e + 2, d) - rank


def check_binary_system():
    """All coefficients one in (17). This system is not a curve model."""
    d, q = 8, 6
    F = field(2)
    c = {pair: 1 for pair in combinations(range(d + 1), 2)}
    nullities = []
    size = z = 0
    for w, mult, data in blocks(d, q):
        assert w == len(nullities) + 1
        loss = len(data) - gauss(matrix(data, c, F[1]), F)
        nullities.append(loss)
        size += mult * len(data)
        z += mult * loss
    assert nullities == [0] * 15 + [
        1, 1, 2, 3, 5, 5, 7, 7, 10, 9, 12, 11, 15, 13, 17, 16, 21
    ]
    assert size == 45045 and z == 289
    assert row_exponent(q, 2) == 2 and det_length(q, 2) == 390
    print("Binary system", size, size - z, z, flush=True)


def check_table(full_direct=False):
    for p, r, b in FIELDS:
        F = field(p, r)
        assert F[-1] == b
        assert len(set(F[4][:30])) == 30
    print("Each line gives genus, characteristic, model, columns, rank, nullity.")
    for g in range(5, 16):
        h = g // 2
        for col, (p, r, _) in enumerate(FIELDS):
            for model in "NTR":
                l = r if model == "N" else 1
                z = dimensions(g, p, model, l)
                assert z == TABLE[model][g - 5][col], (g, p, model, z)
                size = (2 * h + 1) * C(g - 1, g - h - 2)
                print(g, p, model, size, size - z, z)
                if model == "T":
                    assert (z > 0) == (2 * p <= g + 1)
                    if p == 2:
                        assert z == h * C(g - 1, h + 1)
                if model == "R":
                    if p >= ((g - 1) // 2):
                        assert z == 0
                    if p == 2:
                        assert z == h * C(g - 3, h + 1)
                if model == "N":
                    if g % 2:
                        q = h - 1
                        assert (z == 0) == digit_good(q, p)
                        assert z <= det_length(q, p) <= row_exponent(q, p) * z
                        if p == 2 or h % 2 == 0:
                            assert (z - h * h * C(2 * h, h) // (h + 1)) % 2 == 0
                        if q == p:
                            assert z == C(2 * p, p - 2)
                    else:
                        if digit_good(h - 1, p) or digit_good(h - 2, p):
                            assert z == 0
                        assert hilbert_W(h, h - 1, p, r) == z
                    if g <= 10:
                        assert original_nodes(g, field(p, r)) == z
                if full_direct or g <= 11 or (g <= 13 and model != "N"):
                    assert original_surface(g, p, model, field(p, l)) == z
        print("g", g, "checked", flush=True)


def product2(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
    return z


def rem2(x, y):
    while x and x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length() - y.bit_length())
    return x


def gcd2(x, y):
    while y:
        x, y = y, rem2(x, y)
    return x


def orbit_polys(g, m, l):
    def mul(x, y):
        return rem2(product2(x, y), m)

    def orbit(a):
        result = []
        while a not in result:
            result.append(a)
            a = mul(a, a)
        return result

    def times(poly, a):
        v = [0] + poly
        for k, b in enumerate(poly):
            v[k] ^= mul(b, a)
        return v

    def power(x, l):
        v = 1
        for _ in range(l):
            v = mul(v, x)
        return v

    U = orbit(2)
    V = orbit(power(2, l))
    assert len(set(U + V)) == 2 * g
    basis = [[0] * (2 * g - 1) for _ in range(g)]
    for a, b in zip(U, V):
        t = [a ^ b]
        for u in U + V:
            if u not in (a, b):
                t = times(t, u)
        for j in range(g):
            for i, c in enumerate(t):
                basis[j][i] ^= c
            t = [mul(a, c) for c in t]
    assert all(c in (0, 1) for row in basis for c in row)
    return [sum(c << i for i, c in enumerate(row)) for row in basis]


def orbit_nullity(g, m, l, mask_a, mask_b):
    """Full linear Koszul matrix after two regular linear forms, bit-packed over F2."""
    assert m.bit_length() == g + 1 and irred(g, m)
    S = orbit_polys(g, m, l)

    def reduce2(v, P):
        while v and v.bit_length() in P:
            v ^= P[v.bit_length()]
        return v

    def combi(c):
        z = 0
        for i, x in enumerate(S):
            if c >> i & 1:
                z ^= x
        return z

    A, B = combi(mask_a), combi(mask_b)
    assert gcd2(A, B) == 1 and max(A, B).bit_length() == 2 * g - 1
    Y = {}
    X = []
    for s in [A, B] + S:
        v = reduce2(s, Y)
        if v:
            if len(Y) >= 2:
                X.append(s)
            Y[v.bit_length()] = v
    n = g - 2
    h = g // 2
    assert n == len(X)
    P = {}
    for u in [A, B]:
        for v in S:
            x = reduce2(product2(u, v), P)
            if x:
                P[x.bit_length()] = x
    assert len(P) == 2 * g - 1

    def vector(w):
        for k in sorted(P, reverse=True):
            if w >> (k - 1) & 1:
                w ^= P[k]
        return w

    mult = [[vector(product2(s, t)) for t in X] for s in X]
    Z = {}

    def encode(w):
        z = 0
        while w:
            k = w.bit_length()
            if k not in Z:
                Z[k] = (w, 1 << len(Z))
            t, u = Z[k]
            w ^= t
            z ^= u
        return z

    M = [[encode(w) for w in row] for row in mult]
    assert n == len(Z)
    D = {a: n * i for i, a in enumerate(combinations(range(n), h - 1))}
    piv = {}
    for a in combinations(range(n), h):
        val = [(i, D[a[:j] + a[j + 1 :]]) for j, i in enumerate(a)]
        for b in range(n):
            w = sum(M[i][b] << t for i, t in val)
            while w:
                k = w.bit_length()
                if k in piv:
                    w ^= piv[k]
                else:
                    piv[k] = w
                    break
    return n * C(n, h) - C(n, h + 1) - len(piv)


def irred(g, m):
    x = 2
    for j in range(1, g + 1):
        x = rem2(product2(x, x), m)
        if j <= g // 2 and gcd2(x ^ 2, m) != 1:
            return False
    return x == 2


def cyclic(g, p, r, step=1, one=False):
    """Cyclic quotient with the extra pair 0, infinity. If p divides n use the polynomial limit."""
    n = g - 1
    h = g // 2
    F = field(p, r)
    add, neg, mul, _, ex, _ = F
    D = len(ex)
    R = ex[n * step % D]
    assert R != 1 and g % 2 == 0
    A = [add[1][neg[ex[(n - i) * step % D]]] for i in range(n)]
    B = [add[ex[(n - i) * step % D]][neg[R]] for i in range(n)]
    assert all(A[1:] + B[1:])

    def mu(i, j):
        k = i + j
        if k == n:
            return 0
        if k < n:
            return mul[A[k]][mul[B[i]][B[j]]]
        return mul[neg[R]][mul[B[k - n]][mul[A[i]][A[j]]]]

    V = range(1, n)
    assert {(i + j) % n for i in V for j in V if mu(i, j)} == set(V)
    blocks = defaultdict(list)
    for a in combinations(V, h):
        for b in V:
            s = (sum(a) + b) % n
            # Reflection maps weight k to -k, rescaling product rows.
            if 2 * s <= n:
                blocks[s].append((a, b))
    z = 0
    for s, block in sorted(blocks.items()):
        ids = {}
        cols = []
        for a, b in block:
            x = {}
            for j, i in enumerate(a):
                c = mu(i, b)
                if c:
                    key = a[:j] + a[j + 1 :]
                    x[ids.setdefault(key, len(ids))] = neg[c] if j % 2 else c
            cols.append(x)
        cols.sort(key=lambda x: (len(x), max(x, default=-1)))
        null = (
            len(cols)
            - gauss(cols, F)
            - sum(sum(a) % n == s for a in combinations(V, h + 1))
        )
        assert null >= 0
        z += null * (2 if s else 1)
        if one:
            print(s, null, flush=True)
    return z


def other_nodes():
    for g, m, l, a, b, z in [
        (12, 4119, 511, 32, 1, 1),
        (14, 16417, 57, 4, 1, 0),
        (15, 32771, 197, 1, 2, 299),
    ]:
        assert orbit_nullity(g, m, l, a, b) == z
        print("Frobenius orbits", g, 2, z, flush=True)
    F = field(3, 4)
    points = F[4].copy()
    points[0], points[20] = points[20], points[0]
    assert original_nodes(10, F[:4] + (points, F[-1])) == 0
    assert cyclic(14, 5, 2) == 0
    print("Extra nodal vanishings (10,3), (14,5) checked.", flush=True)


def main():
    if not __debug__:
        raise RuntimeError("Please run without -O")
    if set(sys.argv[1:]) - {"--extended", "--full-direct"}:
        raise SystemExit("Usage: python3 -B verify.py [--extended] [--full-direct]")
    check_coefficients()
    check_geometry_numbers()
    print("Binomial, dimension, positivity and digit checks passed.", flush=True)
    for q, p, r in [
        (2, 2, 3),
        (3, 2, 3),
        (3, 3, 2),
        (4, 2, 3),
        (4, 3, 2),
        (5, 2, 4),
        (5, 3, 2),
        (5, 5, 2),
    ]:
        layers = lifted_test(q, p, r)
        assert not any(layers[row_exponent(q, p):])
        assert layers[0] == TABLE["N"][2 * q - 2][[2, 3, 5, 7].index(p)]
        if q <= 4:
            assert layers == lifted_test(q, p, r, direct=True)
        print("DVR check", q, p, layers, "length", sum(layers), flush=True)
    check_binary_system()
    check_table("--full-direct" in sys.argv)
    other_nodes()
    assert field(5, 2)[5] == 8
    assert field(2, 6)[5] == 3
    for p, r, b in [(2, 6, 3), (3, 4, 4), (5, 3, 7), (7, 2, 11)]:
        assert field(p, r)[-1] == b
        assert len(set(field(p, r)[4][:34])) == 34
        g = 16
        z = dimensions(g, p, "N", r)
        assert z == {2: 0, 3: 70, 5: 105, 7: 0}[p]
        size = 17 * C(15, 6)
        print(g, p, "N", size, size - z, z, flush=True)
    if "--extended" in sys.argv:
        for p, r in [(2, 6), (3, 4), (5, 3)]:
            z = dimensions(17, p, "N", r)
            assert (z == 0) == digit_good(7, p) and z == det_length(7, p)
            print(17, p, "N", 17 * C(16, 7), 17 * C(16, 7) - z, z, flush=True)
        for p, r, bound in [(3, 4, 5), (5, 3, 11)]:
            assert cyclic(16, p, r) == bound
            print("Cyclic limit", 16, p, bound, flush=True)
    print("Computing the (17,7) dilation matrix ...", flush=True)
    z = dimensions(17, 7, "N", 2)
    assert z == C(14, 5) == 2002 == det_length(7, 7)
    print(17, 7, "N", 17 * C(16, 7), 17 * C(16, 7) - z, z)
    print("PASS")


if __name__ == "__main__":
    main()
