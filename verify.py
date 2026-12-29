"""Exact finite examples for 'Small polynomial values at synchronized times'.

Run with Python 3.10 or later and assertions enabled. No external inputs.
The checks illustrate finite steps, not the asymptotic results.
"""

from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt


def floor(x):
    return x.numerator // x.denominator


def least_true(predicate):
    """Locate the first nonnegative integer satisfying a monotone predicate."""
    lo, hi = -1, 1
    while not predicate(hi):
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if predicate(mid):
            hi = mid
        else:
            lo = mid
    return hi


def rank(rows):
    """Rational rank by integer row operations."""
    basis = {}
    for row in rows:
        a = list(row)
        for i in range(len(a)):
            x = a[i]
            if not x:
                continue
            if i not in basis:
                basis[i] = a
                break
            b = basis[i]
            a = [b[i] * y - x * z for y, z in zip(a, b)]
            divisor = gcd(*a) or 1
            a = [y // divisor for y in a]
    return len(basis)


def interval_checks():
    """Compare both greedy bases with ranks on every unit cell."""
    intervals = [(1, 6), (2, 4), (2, 7), (5, 7), (8, 10)]
    vectors = [(1, 0, 0), (0, 1, 0), (1, 1, 0), (0, 0, 1), (1, -1, 2)]
    total = strict = 0
    for rows in product(vectors, repeat=len(intervals)):
        d = rank(rows)

        def greedy(endpoint, sign):
            selected = []
            for j in sorted(range(len(rows)),
                            key=lambda i: sign * intervals[i][endpoint]):
                if rank([rows[i] for i in selected] + [rows[j]]) > len(selected):
                    selected.append(j)
            assert len(selected) == d
            return sum(intervals[i][endpoint] for i in selected)

        difference = greedy(1, -1) - greedy(0, 1)
        integral = union = 0
        for t in range(10):
            left = [v for v, (a, _) in zip(rows, intervals) if a <= t]
            right = [v for v, (_, b) in zip(rows, intervals) if b > t]
            covered = any(a <= t < b for a, b in intervals)
            common = rank(left) + rank(right) - d
            assert common >= int(covered)
            union += covered
            integral += common
        assert difference == integral >= union
        strict += difference > union
        total += 1
    assert 0 < strict < total
    print(f"Interval families: {total}, strict length comparisons: {strict}")


def taylor(poly, center, scale):
    """Coefficient dictionary of P(center + scale*y) in two variables."""
    out = {}
    for (a, b), c in poly.items():
        for i, j in product(range(a + 1), range(b + 1)):
            term = (c * comb(a, i) * comb(b, j)
                    * center[0]**(a-i) * center[1]**(b-j)
                    * scale[0]**i * scale[1]**j)
            out[i, j] = out.get((i, j), 0) + term
    return {k: v for k, v in out.items() if v}


def affine_checks():
    tests = [{(0, 1): 1, (2, 0): -1},
             {(2, 1): 3, (0, 3): F(-1, 7), (1, 0): 5, (0, 0): F(1, 2)}]
    count = 0
    for lam in (F(3, 2), F(9, 8), F(5, 3)):
        x = [floor(F(11, 7) * lam**j) for j in range(40)]
        for m in ((4, 8), (9, 18), (16, 32)):
            for shifts in product(range(-3, 4), repeat=2):
                start = [x[j] for j in m]
                end = [x[j+d] for j, d in zip(m, shifts)]
                D = [lam**d for d in shifts]
                C = [t - a*s for s, t, a in zip(start, end, D)]
                for P in tests:
                    lhs = taylor(taylor(P, C, D), start, (1, 1))
                    rhs = taylor(P, end, D)
                    assert lhs == rhs
                    count += 1
    print(f"Affine Taylor identities: {count}")


def nested_grid(left, right, grid, lam, t):
    k = floor(left / grid) + 1
    start = grid * k
    stop = start + 1 / (4 * lam**t)
    assert left < start < stop < right
    return k, start, stop


def scaled_cube_floor(alpha, k, N):
    """floor(alpha*N*2**(k/3)) via exact cubing."""
    target = (alpha * N)**3 * F(2)**k
    return least_true(lambda m: m**3 > target) - 1


def doubling(p, alpha, beta, overlap):
    """Theorem 8 for r=2 and K_0=1, with q=2 and N/2 <= n <= N."""
    N = 512
    q, lam = 2, F(p, 2)
    left, right = F(1), F(2)
    bands = {}
    for j in range(-1, 3):
        s = scaled_cube_floor(alpha, 2*j, N)
        t = scaled_cube_floor(F(1), 2*j, N)
        grid = F(q**t, p**s)
        k, left, right = nested_grid(left, right, grid, lam, t)
        bands[j] = (s, t, k)
    Z = (left + right) / 2
    values = {}
    for s, t, k in bands.values():
        for m in range(s, t + 1):
            actual = floor(Z * lam**m)
            assert actual == k * p**(m-s) * q**(t-m)
            values[m] = actual

    hits = set()
    double_hits = 0
    for n in range(N//2, N+1):
        witnesses = 0
        for k in range(-3, 2):
            # Outside this k-range the intervals miss [1/2,1].
            if (alpha*N)**3 * F(2)**k <= n**3 <= (beta*N)**3 * F(2)**k:
                i = k % 2
                j = (k + 3*i) // 2
                assert k == 2*j - 3*i
                s, t, _ = bands[j]
                m = 2**i * n
                assert s <= m <= t
                # beta <= 99/100 gives t-m >= n/198 for n >= 198.
                assert 198*(t-m) >= n
                assert values[m] % (2**((n+197)//198)) == 0
                hits.add(n)
                witnesses += 1
        double_hits += witnesses > 1
    assert bool(double_hits) == overlap
    assert (len(hits) == N//2 + 1) == overlap
    print(f"Doubling times, {p}/2: {len(values)} floor identities, "
          f"{len(hits)} covered, {double_hits} covered twice")


def free_pairs():
    p, q, N = 3, 2, 400
    lam = F(p, q)
    s = least_true(lambda j: p**j >= q**N) + isqrt(N)
    k, left, right = nested_grid(F(1), F(2), F(q**N, p**s), lam, N)
    Z = (left + right) / 2
    high = set()
    for n in range(1, N+1):
        v = floor(Z * lam**n)
        if n >= s:
            assert v == k * p**(n-s) * q**(N-n)
            assert v % 2**((N-s)//2) == 0 or v % 3**((N-s)//2) == 0
            high.add(n)
    count = sum(i in high or j in high
                for i, j in product(range(1, N+1), repeat=2))
    assert count == N**2 - (s-1)**2
    print(f"Unrestricted pairs: {count} meet the band [{s}, {N}]")


def several_primes():
    """Theorem 10 with weights 1/8, 1/4, 1/8 and degrees 2, 1, 3."""
    lam = F(9, 2)
    for N in (144, 225, 256):
        s = least_true(lambda j: 3**(14*j) >= (2**9 * 5)**N) + isqrt(N)
        grid = F(2**((9*N+7)//8) * 5**((N+7)//8), 3**((7*s)//4))
        k, left, right = nested_grid(F(1), F(2), grid, lam, N)
        Z = (left + right) / 2
        for n in range(s, N+1):
            x = floor(Z * lam**n)
            assert x == k * grid * lam**n
            for prime, den, degree in [(2, 8, 2), (3, 4, 1), (5, 8, 3)]:
                assert x**degree % prime**((degree*n+den-1)//den) == 0
        print(f"Primes 2, 3, 5: {N-s+1} joint tests in [{s}, {N}]")


def center_bands(s):
    """Enumerate simultaneous one-step blocks in [1,2) in two ways.

    Here lambda=3/2 and the test is v_2(floor(Z*lambda**n)) >= n/8.
    Return (left, right, centers) with half-open parameter intervals.
    """
    t = s + 1
    lam = F(3, 2)
    a, b = lam**s, lam**t
    ms, mt = 2**((s+7)//8), 2**((t+7)//8)
    grid = F(2**t * mt, 3**s)
    assert ms >= 4 and 2*mt % ms == 0
    # Directly intersect the two integer-floor cells. Since x is even,
    # the only possible second floors are 3*x/2 and its successor.
    direct = []
    for x in range((floor(a)//ms)*ms, floor(2*a)+1, ms):
        for y in (3*x//2, 3*x//2+1):
            if y % mt:
                continue
            lo = max(F(1), x/a, y/b)
            hi = min(F(2), (x+1)/a, (y+1)/b)
            if lo < hi:
                assert x/a == y/b
                direct.append((lo, hi, (x/a,)))
    # Independently use the grid spacing from the block construction.
    model = []
    for k in range(floor(1/grid), floor(2/grid)+1):
        center = k*grid
        lo, hi = max(F(1), center), min(F(2), center + 1/b)
        if lo < hi:
            model.append((lo, hi, (center,)))
    assert direct == model and len(model) > 1
    assert grid > 2/b
    return grid, model


def intersect_bands(first, second):
    """Merge two sorted lists of pairwise disjoint half-open intervals."""
    i = j = 0
    out = []
    while i < len(first) and j < len(second):
        a, b, c = first[i]
        x, y, z = second[j]
        lo, hi = max(a, x), min(b, y)
        if lo < hi:
            out.append((lo, hi, c+z))
        i += b <= y
        j += y <= b
    return out


def center_checks():
    """Test the first split and nonzero suffix used in Lemma 12."""
    lam = F(3, 2)
    for starts in ((11, 20, 32), (16, 25, 36)):
        live = [(F(1), F(2), ())]
        grids = []
        counts = []
        for s in starts:
            g, intervals = center_bands(s)
            grids.append(g)
            live = intersect_bands(live, intervals)
            counts.append(len(live))
        vectors = [v for a, b, v in live]
        assert len(set(vectors)) == len(vectors) > 1
        assert all(len({v[:i] for v in vectors}) <= counts[i-1]
                   for i in range(1, len(starts)+1))
        splits = [0]*len(starts)
        for i, v in enumerate(vectors):
            for w in vectors[:i]:
                differences = [a-b for a, b in zip(v, w)]
                first = next(j for j, y in enumerate(differences) if y)
                splits[first] += 1
                gap = differences[first]
                assert gap >= grids[first]
                for y in differences[first:]:
                    assert abs(y-gap) <= 2/lam**(starts[first]+1) < gap
                    assert y > 0
        assert sum(splits) == comb(len(vectors), 2)
        print(f"Center starts {starts}: counts {counts}, first splits {splits}")


def shared_prefix():
    """A common first center contributes no spacing to a later difference."""
    lam = F(3, 2)
    for N in (128, 256, 512, 1024):
        # The same 2-adic test as center_bands. Both right endpoints
        # are multiples of 8, so each grid has no rounding slack.
        endpoints = (N//4, N)
        starts = [7*t//8 for t in endpoints]
        grids = [F(2**(9*t//8), 3**s) for s, t in zip(starts, endpoints)]
        g, h = grids
        A = g*(floor(1/g)+1)
        B = h*(floor(A/h)+1)
        assert 1 < A < B < B+h < A + lam**(-endpoints[0])/4 < 2
        for Z in (B, B+h):
            for s, t, center in zip(starts, endpoints, (A, Z)):
                for n in range(s, t+1):
                    x = floor(Z * lam**n)
                    assert x == center * lam**n and x % 2**((n+7)//8) == 0
        # exp(-C*N+R*(N-starts[1])) is exactly h. Counting the initial
        # interval too would overstate the gap by 3**(N//32).
        gap = (B+h)-B
        whole = F(2**(9*N//8), 3**N) * 3**sum(
            t-s for t, s in zip(endpoints, starts))
        assert whole/gap == 3**(N//32)
        print(f"Shared prefix at N={N}: omitted spacing factor 3^{N//32}")


def digits():
    """Check real column ranks and the affine expansion used in Corollary 14."""
    p, q = 9, 8
    lam = F(p, q)
    states, word = [1], []
    for _ in range(140):
        d = (-p * states[-1]) % q
        word.append(d)
        states.append((p * states[-1] + d) // q)
    checks = 0
    for m in (17, 21, 23):
        for n in (m+2, m+5, 2*m, 3*m):
            w, h = 4, 32
            cols = sorted(set(range(m, m+w+1)) | set(range(n, n+w+1)))
            matrix = [[word[u+j] for j in cols] for u in range(h)]
            assert rank(matrix) == len(cols)
            for i in (m, n):
                for v in range(2*w+1):
                    c = sum(p**(v-1-k) * q**k * word[i+k] for k in range(v))
                    assert 0 <= c <= (q-1)*(p**v-q**v)//(p-q)
                    assert q**v * states[i+v] == p**v * states[i] + c
                    assert q**(2*w) * lam**v == q**(2*w-v) * p**v
            checks += 1
    print(f"Digit matrices of full column rank over Q: {checks}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    interval_checks()
    affine_checks()
    doubling(3, F(9, 10), F(97, 100), False)
    doubling(7, F(78, 100), F(99, 100), True)
    free_pairs()
    several_primes()
    center_checks()
    shared_prefix()
    digits()
    print("All finite checks passed.")
