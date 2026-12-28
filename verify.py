"""Finite checks for essential spectral gaps for convex cocompact surfaces.

Only the Python standard library is required. The spectral theorem is analytic.
The independent word and trace calculations below use integer and rational bounds.
"""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt

A = (5, 3, 3, 2)
B = (13, -8, -8, 5)
I = (1, 0, 0, 1)


def adjugate(g):
    """Invert a unimodular matrix, preserving any common scale on its entries."""
    a, b, c, d = g
    return d, -b, -c, a


def mul(g, h):
    a, b, c, d = g
    u, v, w, x = h
    return a * u + b * w, a * v + b * x, c * u + d * w, c * v + d * x


def matrices(t):
    g = mul(B, (1, t, 0, 1))
    return (A, adjugate(A), g, adjugate(g))


def trace(w, gens):
    mat = I
    for x in w:
        mat = mul(mat, gens[x])
    return mat[0] + mat[3]


def minrot(w):
    return min(w[j:] + w[:j] for j in range(len(w)))


def inverse(w):
    return tuple(x ^ 1 for x in reversed(w))


def canonical(w):
    return min(minrot(w), minrot(inverse(w)))


def bracelets(n):
    # Build lexicographically minimal necklaces via least period of prefixes.
    # At a 1-indexed position j, equality extends the period, excess resets it.
    w = [0] * (n + 1)

    def visit(j, k):
        if j > n:
            if k == n and w[n] != (w[1] ^ 1):
                word = tuple(w[1:])
                if word < minrot(inverse(word)):
                    yield word
            return
        lo = w[j - k]
        for x in range(lo, 4):
            if j > 1 and x == (w[j - 1] ^ 1):
                continue
            w[j] = x
            yield from visit(j + 1, k if x == lo else j)

    yield from visit(1, 1)


def validate(words, n, primitive):
    count = pow(3, n) + 2 + pow(-1, n)
    primitive[n] = count - sum(primitive[k] for k in range(1, n) if n % k == 0)
    assert len(set(words)) * 2 * n == len(words) * 2 * n == primitive[n]
    for w in words:
        assert len(w) == n and canonical(w) == w
        assert all(w[j - 1] != (w[j] ^ 1) for j in range(n))
        assert all(w != w[:k] * (n // k) for k in range(1, n) if n % k == 0)


def stats(counter):
    return (
        sum(counter.values()),
        len(counter),
        max(counter.values()),
        sum(v * v for v in counter.values()),
    )


def deformation(n, words):
    # Each trace polynomial has degree at most n. Values determine it up to sign.
    mats = [matrices(t) for t in range(n + 1)]

    def key(w):
        ts = tuple(trace(w, g) for g in mats)
        assert abs(ts[0]) > 2
        return ts if ts[0] > 0 else tuple(-v for v in ts)

    polys = {w: key(w) for w in words}
    rev = {w: canonical(w[::-1]) for w in words}
    assert all(rev[rev[w]] == w and polys[rev[w]] == polys[w] for w in words)
    formal = Counter(polys.values())
    base = Counter(p[0] for p in polys.values())
    by_rev = Counter(min(w, rev[w]) for w in words)
    # Clear the common denominator at t=1/101 in every generator.
    m = 101
    g = tuple(a * m for a in A)
    h = mul(B, (m, 1, 0, m))
    gm = (g, adjugate(g), h, adjugate(h))
    values = {w: abs(trace(w, gm)) for w in words}
    assert min(values.values()) > 2 * pow(m, n)
    rational = Counter(values.values())
    images = defaultdict(set)
    for w in words:
        images[polys[w]].add(values[w])
    assert all(len(t) == 1 for t in images.values())
    row = tuple(stats(table) for table in (by_rev, formal, base, rational))
    print("n", n, "reversal / polynomial / t=0 / t=1/101", row)
    print(
        "histograms",
        [sorted(Counter(tab.values()).items()) for tab in (formal, base, rational)],
    )
    expected = {
        8: ((405, 253, 2, 709), (405, 253, 2, 709), (405, 252, 2, 711)),
        9: ((1092, 624, 2, 2028), (1092, 620, 4, 2060), (1092, 620, 4, 2060)),
        10: ((2940, 1628, 2, 5564), (2940, 1608, 4, 5700), (2940, 1606, 4, 5710)),
    }
    assert row[:3] == expected[n] and row[3] == row[1]
    assert set(base.values()) <= {1, 2, 4} and set(formal.values()) <= {1, 2, 4}
    assert (row[2][-1] - row[1][-1]) // 2 == {8: 1, 9: 0, 10: 5}[n]
    assert (row[1][-1] - row[0][-1]) // 2 == {8: 0, 9: 16, 10: 68}[n]
    return row


# All comparisons use outward integer bounds. Use Q for the exponential
# series and the geometric bound on its positive tail.
@lru_cache(None)
def exp_bounds(z):
    assert 0 <= z <= 22
    u = tot = Q(1)
    for j in range(1, 129):
        u = u * z / j
        tot += u
    return tot, tot + u * z / (129 - z)


def cone_certificate():
    # Eigenvalues are roots of X^2-tr X+1. The test values lie below them.
    for tr, L, lower in ((7, Q(34, 5), Q(13, 5)), (18, Q(179, 10), Q(69, 10))):
        assert L > 1 and L * L - tr * L + 1 < 0
        u = Q(1, 16)
        assert (2 + u) / (1 - 2 * u) < u * pow(L, 2)
        assert pow(L, 2) * pow(1 - 2 * u, 2) > pow(lower, 2) * 5 * (1 + pow(u, 2))
        assert pow(L, 2) > 25 * (1 + pow(u, 2))
    k = Q(13, 5) * Q(69, 10)
    assert 9 < k < 25 and pow(k, 7) > exp_bounds(Q(20))[1]
    assert 126 < pow(3, 5) < pow(k, 2)  # log(3)/log(k) < 2/5
    assert 2 * u / (1 - u * u) < Q(1, 2)
    assert mul(A, adjugate(A)) == mul(B, adjugate(B)) == I
    assert A[1] == A[2] and B[1] == B[2]
    assert trace([0], matrices(0)) == 7 and trace([2], matrices(0)) == 18


DEN = 1 << 112


@lru_cache(None)
def eigen(t):
    # floor(DEN * exp(ell/2)), with width 1/DEN.
    assert t > 2
    return (t * DEN + isqrt((t * t - 4) * pow(DEN, 2))) // 2


def threshold(z):
    lo, hi = exp_bounds(z)
    v = int(lo * DEN)
    assert hi * DEN < v + 1
    return v


def close(v, w, E):
    # w>=v are the floored eigenvalues. Decide ell(w)-ell(v) <= 2 log(exp(z)).
    if (w + 1) * DEN <= v * E:
        return True
    assert w * DEN > (v + 1) * (E + 1)
    return False


def windows(traces):
    cells = defaultdict(Counter)
    cuts = [threshold(Q(k, 2)) for k in range(24, 41)]
    for t, m in traces.items():
        v = eigen(t)
        assert v not in cuts
        k = sum(v > c for c in cuts)
        if 0 < k < len(cuts):
            cells[23 + k][t] = m
    rows = []
    for L in range(24, 40):
        table = cells[L]
        n, k, mm, sq = stats(table)
        assert n * n <= sq * k and n <= sq
        T = 1 << (L // 3)
        E = threshold(Q(1, 2 * T))
        # All ordered pairs at separation <= 1/T by monotonicity.
        ts = sorted(table)
        loc = [eigen(t) for t in ts]
        end = 0
        cum = [0]
        for t in ts:
            cum.append(cum[-1] + table[t])
        near = 0
        for i, t in enumerate(ts):
            end = max(end, i + 1)
            while end < k and close(loc[i], loc[end], E):
                end += 1
            near += 2 * table[t] * (cum[end] - cum[i + 1])
        assert sq + near <= n * n and near % 2 == 0
        assert sq + near == sum(
            table[t] * table[v]
            for t in ts
            for v in ts
            if close(eigen(min(t, v)), eigen(max(t, v)), E)
        )
        rows.append((L, n, k, mm, sq, T, sq + near))
    print("L, N, K, max, square, T, ordered near-inclusive")
    for row in rows:
        print(*row)
    assert rows == [
        (24, 11, 10, 2, 13, 256, 19),
        (25, 25, 15, 2, 45, 256, 81),
        (26, 11, 8, 2, 17, 256, 17),
        (27, 39, 27, 2, 63, 512, 87),
        (28, 32, 23, 2, 50, 512, 86),
        (29, 56, 35, 2, 98, 512, 154),
        (30, 51, 33, 2, 87, 1024, 135),
        (31, 79, 46, 2, 145, 1024, 281),
        (32, 102, 63, 2, 180, 1024, 336),
        (33, 106, 66, 2, 186, 2048, 240),
        (34, 168, 96, 4, 324, 2048, 556),
        (35, 162, 94, 2, 298, 2048, 510),
        (36, 240, 141, 2, 438, 4096, 780),
        (37, 318, 180, 4, 606, 4096, 1100),
        (38, 450, 243, 4, 906, 4096, 1848),
        (39, 368, 206, 2, 692, 8192, 1160),
    ]
    return tuple(rows)


def analytic_checks():
    # The affine identities are checked at both endpoints and two other dimensions.
    for d in (Q(2, 5), Q(1, 2), Q(4, 7), Q(2, 3)):
        gain = 3 * d / 2 - (1 - d)
        beta = Q(1, 2) - d + gain / 6
        assert beta == (4 - 7 * d) / 12
        assert beta - (Q(2, 5) - 3 * d / 4) == (5 * d - 2) / 30
        edge = Q(1, 2) - beta
        assert edge == (7 * d + 2) / 12
        assert d - edge == (5 * d - 2) / 12
        assert edge - d / 2 == (d + 2) / 12
        assert gain == 5 * d / 2 - 1
        if Q(2, 5) <= d <= Q(4, 7):
            assert (gain == 0) == (d == Q(2, 5))
            assert (beta == 0) == (d == Q(4, 7))
            assert min(gain, beta) >= 0
        # Exponents at w_i = h^rho_i. Keep the two density factors.
        powers = (Q(1, 2), Q(2, 3), Q(9, 10), Q(1))
        for s1, s2 in product(powers, repeat=2):
            mass = (s1 + s2) * (1 - d) / 2
            density = (2 - s1 - s2) * (1 - d)
            exponent = -Q(1, 2) + mass + density / 6 + gain / 6
            assert exponent == beta - density / 3
            assert exponent >= beta - density / 2
        if d == Q(1, 2):
            assert beta == Q(1, 24) > Q(1, 40) > Q(1, 64)
            assert beta - Q(1, 64) == Q(5, 192) and beta - Q(1, 40) == Q(1, 60)
            assert d / 2 < Q(1, 2) - beta == Q(11, 24)
        for s in (Q(0), d / 2, d):
            assert (3 * s + 2 * d) / 2 <= min(s + 2 * d, s + 1)
    # Both branches of the incidence exponent and the frequency average.
    grid = [Q(i, 60) for i in range(1, 60)]
    for d in grid:
        tau = min(d, 1 - d / 2)
        assert d <= min(2 * tau, 2 - 2 * tau)
        assert tau + d / 2 == min(3 * d / 2, 1)
        for s in (d / 3, d / 2, d):
            assert min(2 * tau, (s + 2 * tau) / 2, 1) == tau + s / 2
        # Normalized fourth moment, length factors, division by HS squared.
        moment = -d + 4 * d - 2
        assert moment == 3 * d - 2 and moment - (2 * d - 1) == d - 1
        if d == Q(1, 2):
            assert moment / 4 == -Q(1, 8)
        for e in grid:
            largest_shell = max(-d, -d - (e - d))
            assert largest_shell == -min(d, e)
            assert largest_shell + d + e - 1 == max(d, e) - 1
    # Substitute V >= p^4/x^3 in the bound for V^(3/4).
    xpower = Q(1, 4) + 3 * Q(3, 4)
    assert xpower == Q(5, 2) and xpower + Q(1, 2) == 3
    # Line coordinates, the two rescalings, and the sign of the pin derivative.
    for a, b, c in product(
        (Q(-1), Q(2)), [Q(j, 128) for j in range(7)], [Q(j, 128) for j in range(7)]
    ):
        if b == c:
            continue
        D = abs(b - c)
        v0 = (b + c) / 2
        o = v0 + D / 4
        m = a - 2 / (1 / (a - b) + 1 / (a - c))
        assert m == v0 + pow(b - c, 2) / (4 * (a - v0))
        z, v = (b - o) * (c - o) / D, v0 - o
        theta, e = D / (a + m - 2 * o), (a - o) * (m - o) / (a + m - 2 * o)
        assert v == theta * z + e and v * v - D * z == pow(b - c, 2) / 4
        assert 1 - pow(b - c, 2) / (4 * pow(a - v0, 2)) > 0
        R, ell = Q(1, 8), Q(1, 4)
        h0, b0 = Q(1, 64), Q(-1, 64)
        assert (v - h0 * z - b0) / R == (theta - h0) / R * z + (e - b0) / R
        assert (v - b0) / ell - theta * (z - h0) / ell == (e - b0 + theta * h0) / ell
    # Check the evenly spaced ranks used to trim a family of directions.
    for degree in range(1, 33):
        for m in range(1, degree + 1):
            ranks = {j * degree // m for j in range(m)}
            assert len(ranks) == m
            prefix = [0]
            for i in range(degree):
                prefix.append(prefix[-1] + (i in ranks))
            for left in range(degree):
                for right in range(left + 1, degree + 1):
                    count = prefix[right] - prefix[left]
                    assert degree * (count - 2) <= m * (right - left)
    # Finite direction profiles satisfying only the terminal suffix bound.
    n = 10
    for bits in product(range(2), repeat=n):
        H = [sum(bits[:j]) for j in range(n + 1)]
        if any(2 * (H[n] - H[j]) > n - j for j in range(n + 1)):
            continue
        ends = (
            [0]
            + [min(range(n + 1), key=lambda j: 8 * H[j] - s * j) for s in range(1, 4)]
            + [n]
        )
        for s, (a, b) in enumerate(zip(ends, ends[1:])):
            assert a <= b and 8 * (H[b] - H[a]) <= (s + 1) * (b - a)
            assert all(8 * (H[t] - H[a]) >= s * (t - a) for t in range(a, b + 1))
    # For an n-cycle S the Newton recurrence gives det(I-zS) = 1-z^n.
    for n in range(2, 19):
        coeff = [Q(1)]
        for j in range(1, 2 * n + 1):
            coeff.append(
                -sum(n * coeff[j - k] for k in range(n, j + 1, n)) / j
                if j >= n
                else Q(0)
            )
        assert coeff == [1] + [0] * (n - 1) + [-1] + [0] * n
    print("Rational exponent identities passed. No spectral assertion tested.")


def selection_checks():
    """Small tests of cumulative rounding and of maximizing a slope interval."""
    # Normalized masses in quarters. An integer is counted at the left end.
    for lengths in product(range(5), repeat=5):
        ends = [0]
        for length in lengths:
            ends.append(ends[-1] + length)
        kept = [sum(k % 4 == 0 for k in range(a, b))
                for a, b in zip(ends, ends[1:])]
        assert max(kept) <= 1 and 4 * sum(kept) >= ends[-1]
        for i in range(5):
            for j in range(i + 1, 6):
                assert abs(4 * sum(kept[i:j]) - (ends[j] - ends[i])) < 4
    # With zeta = 1/2 compare squared scores to avoid numerical roots.
    for mask in range(1, 1 << 8):
        cells = [(i, i + width) for width in (1, 2, 4, 8)
                 for i in range(0, 8, width)]
        def count(i, j):
            return sum((mask >> k) & 1 for k in range(i, j))
        left, right = max(cells, key=lambda ij: Q(count(*ij) ** 2, ij[1] - ij[0]))
        m, width = count(left, right), right - left
        assert 8 * m * m >= count(0, 8) ** 2 * width
        for i, j in cells:
            if left <= i and j <= right:
                assert count(i, j) ** 2 * width <= m * m * (j - i)
    print("Cumulative rounding: 3125 cases. Slope selections: 255 cases.")


def row_moments(rows, row_weights, column_weights):
    """Return the support mass x, edge mass p, second moment Q and fourth V."""
    masses = [
        sum(w for j, w in enumerate(column_weights) if mask & (1 << j)) for mask in rows
    ]
    x = sum(w for w, q in zip(row_weights, masses) if q)
    p, second, fourth = (
        sum(w * pow(q, k) for w, q in zip(row_weights, masses)) for k in (1, 2, 4)
    )
    assert pow(second, 2) <= x * fourth
    assert pow(p, 4) <= pow(x, 3) * fourth
    return x, p, second, fourth


def check_thresholds(row, column, lam, lam_prime):
    """Check the scalar implication of the two fourth-moment bounds, squared."""
    assert 0 <= lam <= 1 and 0 <= lam_prime <= 1
    x, p, q, v = row
    y, p_transpose, qt, vt = column
    assert p == p_transpose
    assert q <= y * y and qt <= x * x
    if p == 0 or lam == 0 or lam_prime == 0:
        assert lam * lam_prime * p == 0
        return
    assert min(x, y, q, v, qt, vt) > 0
    # Each cost is the square of the coefficient needed for the row
    # or column inequality. Raising to the twelfth power avoids roots.
    cost = pow(pow(lam, 4) * v, 2) / (y * q)
    cost_t = pow(pow(lam_prime, 4) * vt, 2) / (x * qt)
    lhs = pow(lam * lam_prime, 8) * pow(p, 12)
    assert pow(lam * lam_prime * p, 12) <= lhs <= cost * cost_t * pow(x * y, 6)


def graph_checks():
    """Exhaust the three-by-three graphs, including empty rows and columns."""
    r = Q(1, 4096)
    pins = tuple(-1 + i * r for i in (0, 7, 31))
    points = tuple(i * r for i in (0, 4, 9))
    wa = (Q(1, 5), Q(3, 10), Q(1, 2))
    wb = (Q(1, 7), Q(2, 7), Q(4, 7))
    assert sum(wa) == sum(wb) == 1
    # For every possible row, compare direct near-pair counts in F
    # with the square sum in mesh bins. Only neighboring bins interact.
    for a, mask in product(pins, range(8)):
        selected = [j for j in range(3) if mask & (1 << j)]
        pairs = []
        bins = Counter()
        for i, j in product(selected, repeat=2):
            value = 1 / (a - points[i]) + 1 / (a - points[j])
            weight = wb[i] * wb[j]
            pairs.append((value, weight))
            bins[value // r] += weight
        assert sum(bins.values()) == pow(sum(wb[i] for i in selected), 2)
        direct = sum(w * v for f, w in pairs for g, v in pairs if abs(f - g) <= r)
        square = sum(w * w for w in bins.values())
        assert square <= direct <= 3 * square
    tested = 0
    for rows in product(range(8), repeat=3):
        columns = tuple(
            sum(1 << i for i, mask in enumerate(rows) if mask & (1 << j))
            for j in range(3)
        )
        row = row_moments(rows, wa, wb)
        column = row_moments(columns, wb, wa)
        for lam, lam_prime in product((Q(0), Q(1, 2), Q(1)), repeat=2):
            check_thresholds(row, column, lam, lam_prime)
            tested += 1
    assert tested == 4608
    print("Three-by-three graphs: 512. Graph and threshold combinations:", tested)


def phase_checks():
    # Scaling the two neighborhoods and interpolating the estimates in Appendix C.
    tested = 0
    for d in [Q(i, 420) for i in range(168, 241)]:
        beta = (4 - 7*d) / 12
        for m in range(1, 13):
            weight = Q(6, 2*m + 5)
            strip = -beta + (1-d)/3 - (m+1)*d/6
            assert strip == -(2*m-1)*d/12
            assert weight*strip + (1-weight)*d/2 == 0
            beta_m = Q(1, 2) - d + (5*d-2)/(2*(2*m+5))
            gamma_m = (1-d)*(Q(1, 2) - Q(1, 2*m+5))
            assert weight*beta + (1-weight)*(Q(1, 2)-d) == beta_m
            assert weight*(1-d)/3 + (1-weight)*(1-d)/2 == gamma_m
            assert d/4 - (1-d)/(2*(2*m+5)) >= beta_m - (Q(1, 2)-d)
            if d >= Q(1, 2):
                assert beta_m <= gamma_m/4
            if d == Q(1, 2):
                assert beta_m == Q(1, 4*(2*m+5))
            tested += 1
    # Check the exact line equation in both orders for xy + x^2 y^3.
    values = [Q(j, 64) for j in range(-5, 6)]
    pairs = 0
    for power, other in ((2, 3), (3, 2)):
        for a, b, c in product(values, repeat=3):
            if b*c <= 0 or b == c or not a:
                continue
            o = min(b, c)
            v = (b+c)/2-o
            D = abs(b-c)
            factor = power*a**(power-1)
            slope = other*o**(other-1)
            scale = D*max(abs(b), abs(c))**(other-2)
            z = ((b**other+c**other)/2-o**other-slope*v)/scale
            theta = -factor*scale/(1+factor*slope)
            def phi(x):
                return x + factor*x**other
            e = ((phi(b)+phi(c))/2-phi(o))/(1+factor*slope)
            assert v == theta*z+e
            pairs += 1
    print("Finite-order exponents:", tested, "Polynomial phase identities:", pairs)


def main():
    if not __debug__:
        raise SystemExit("Assertions must be enabled. Run Python without -O or -OO.")
    analytic_checks()
    selection_checks()
    graph_checks()
    phase_checks()
    cone_certificate()
    traces = Counter()
    primitive = {}
    base = matrices(0)
    for n in range(1, 14):
        words = list(bracelets(n))
        validate(words, n, primitive)
        traces.update(abs(trace(w, base)) for w in words)
        if n in (8, 9, 10):
            deformation(n, words)
    total = sum(traces.values())
    assert total == 96174
    print("Primitive unoriented classes through size 13:", total)
    windows(traces)
    print("PASS")


if __name__ == "__main__":
    main()
