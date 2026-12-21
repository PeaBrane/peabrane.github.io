from fractions import Fraction as Q
from math import comb, factorial, isqrt
from resource import RLIMIT_CPU, setrlimit
from signal import alarm
from sys import stderr

alarm(55)
setrlimit(RLIMIT_CPU, (54, 55))
S = 10**16
B = 10**30
TERMS = 36
MAX_T = 154


def require(ok, why):
    if not ok:
        raise ValueError(why)


def upper(x):
    return Q(-(-(x*S) // 1), S)


def root(x):
    y = isqrt((x*B*B) // 1)
    return Q(y + (y*y < x*B*B), B)


def unit_log(x):
    require(1 <= x <= 2, "log argument out of range")
    y = (x-1)/(x+1)
    a, b = y.numerator, y.denominator
    u, v, total = a, b, 0
    for j in range(TERMS):
        total += 2*B*u // ((2*j+1)*v)
        u *= a*a
        v *= b*b
    require(9*B < 4*(2*TERMS+1)*3**(2*TERMS+1), "log remainder")
    return Q(total, B), Q(total+TERMS+1, B)


LOG2 = unit_log(Q(2))


def log_bounds(x):
    x = Q(x)
    require(x >= 1, "log argument below one")
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 1 << shift:
        shift -= 1
    lo, hi = unit_log(x/(1 << shift))
    return lo + shift*LOG2[0], hi + shift*LOG2[1]


def logup(x):
    return log_bounds(x)[1]


def check_threshold(x, q):
    require(log_bounds(q)[0] > x, "strict inequality fails")
    require(logup(q-1) <= x, "predecessor exclusion fails")


def threshold(x):
    low, high = 1, 2
    while log_bounds(high)[0] <= x:
        low, high = high, 2*high
    while low+1 < high:
        mid = (low+high)//2
        if log_bounds(mid)[0] > x:
            high = mid
        else:
            low = mid
    check_threshold(x, high)
    return high


def insertion(e, t):
    return [(t-l, comb(t, l)*comb(l, (l+e)//2)) for l in range(e, t+1, 2)]


def walks():
    ways = [[insertion(e, t) for t in range(MAX_T+1)] for e in (0, 1)]
    rows = [[1]+[0]*MAX_T]
    for d in range(1, 40):
        prev, rows = rows, []
        for k in range(min(4, d)+1):
            e = int(k == d)
            old = prev[k-e]
            new = [0]*(MAX_T+1)
            for t in range(k, MAX_T+1, 2):
                new[t] = sum(f*old[i] for i, f in ways[e][t])
            require(new[k] == factorial(k), "shortest paths")
            rows.append(new)
        require(rows[0][4] == 6*d*(2*d-1), "four-step returns")
        require(rows[1][3] == 3*(2*d-1), "three-step neighbors")
        if d >= 4:
            yield d, rows


def walk_bounds(d, rows):
    M = 2*d
    m = max(40, M)
    r = Q(d, 2*m-1)
    tail = (Q(2*(2*m-1), d-2) * Q(83, 200)**d * r**(d//2)
            * (root(r) if d % 2 else 1))
    cuts = []
    for k in range(1, 5):
        last = 2*m - 2 - k%2
        z = 0
        for t in range(k, last+1, 2):
            z = z*M*M + rows[k][t]
        cuts.append(Q(z, M**last))
    return cuts, tail


def entropy(d, n):
    M = 2*d
    A = (6 if d == 4 else 3)*d
    R = 2*(n-1)+4*d
    lam = (M-2 + root(Q((M-2)**2+4)))/2
    return upper((logup(M*(M-1)) + (n-3)*logup(lam) + d*LOG2[1]
                  - log_bounds(factorial(d-1))[0]
                  + (d-1)*logup(2*(R+A+Q(d, 3)))) / n)


def energy(d, n, U):
    M = 2*d
    a, b, c, e = U
    V = [(a+(M-1)*c)/M, b]
    E = max([e] + [(((M-t)**2 - M+2*t)*e + (M-2*t)*v) / M**2
                   for t, v in enumerate(V, 1)])
    a1, a2 = Q(2*n-2, n), Q(2*n-4, n)
    a3 = Q(2*((n*n)//4), n)-a1
    a4 = n - 1 - a1 - a2 - a3
    require(min(a1, a2, a3, a4) >= 0, "sign")
    p, coeff, A = (2, Q(13, 10), 6*d) if d == 4 else (3, Q(16, 5), 3*d)
    chord = sum(w*Q(1, (4*d+i*(n-1))**p) for i, w in enumerate([1, 2, 1]))/4
    above = 2 / ((Q(99, 50)**p - 2)*A**p)
    return upper(1 + (1+a1)*a + a2*b + a3*c + a4*E + coeff*n*(chord+above))


def score(H, g):
    return upper(H*g/Q(999, 1000)**2)


def display(x):
    require((x*S).denominator == 1, "decimal")
    i, j = divmod(int(x*S), S)
    return f"{i}.{j:016d}"


def coverage(records):
    require([(r[0], r[1]) for r in records] ==
            [(4, 14), (5, 22)]+[(d, d*d) for d in range(6, 40)], "coverage")


def must_fail(name, f, *args):
    try:
        f(*args)
    except ValueError as exc:
        print("rejected", name, str(exc), file=stderr)
        return
    raise RuntimeError("control escaped: " + name)


def main():
    records = []
    for d, rows in walks():
        n = {4: 14, 5: 22}.get(d, d*d)
        cuts, tail = walk_bounds(d, rows)
        U = [upper(v+tail) for v in cuts]
        H = entropy(d, n)
        g = energy(d, n, U)
        x = score(H, g)
        q = threshold(x)
        records.append((d, n, *U, H, g, x, q))
        if d == 4:
            must_fail("q-1", check_threshold, x, q-1)
            must_fail("q+1", check_threshold, x, q+1)
            truncated = score(H, energy(d, n, [upper(v) for v in cuts]))
            bad = threshold(truncated)
            print("d4 omitted walk tail", display(truncated), bad, file=stderr)
            must_fail("omitted walk tail", check_threshold, x, bad)
    coverage(records)
    must_fail("omitted d=6", coverage, records[:2]+records[3:])
    print("d,n,U1,U2,U3,U4,H,g,X,q")
    for d, n, *values, q in records:
        print(d, n, *map(display, values), q, sep=",")


if __name__ == "__main__":
    main()
