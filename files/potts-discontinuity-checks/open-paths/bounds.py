"""Upper bounds for the open-path criterion in dimensions 4 through 24.

Usage: bounds.py [d ...]   (default: every row of rows.csv).  Needs numpy and scipy.
Decimal arithmetic with 34 digits rounds upwards.  The far walk bound is an upper Riemann sum in
double precision, enlarged by a relative 1e-9.
"""
import csv
import math
import sys
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, getcontext, localcontext
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import ive

getcontext().prec = 34
getcontext().rounding = ROUND_CEILING
CAP = 40            # heights above CAP are treated as unconstrained
EXPLICIT = 13       # forks whose distances are averaged explicitly
ETA = D('0.999')


def down(f):
    with localcontext() as c:
        c.rounding = ROUND_FLOOR
        return f()


def up(f):
    with localcontext() as c:
        c.rounding = ROUND_CEILING
        return f()


def ln_up(x):
    return D(x).ln().next_plus()


def ln_dn(x):
    return D(x).ln().next_minus()


def exp_up(x):
    return D(x).exp().next_plus()


def exp_dn(x):
    return D(x).exp().next_minus()


# ---------------------------------------------------------------- Green function
def balanced(d, k):
    v, r = divmod(k, d)
    return [v + 1] * r + [v] * (d - r)


@lru_cache(None)
def walk_green(d, k):
    """Upper bound for max_{|x|>=k} G(x,0), k>=1: exact walk counts up to time 2m-2, then a tail."""
    m = 300 if d == 4 else 120 if d <= 6 else max(60, 2 * d)
    half = (k + 1) // 2
    size = m - half
    fact = [D(1)]
    for i in range(1, 2 * m + 2):
        fact.append(fact[-1] * i)
    low = [D(1)]
    for i in range(1, 2 * m + 2):
        low.append(down(lambda: low[-1] * i))
    coeff = [D(1)] + [D(0)] * (size - 1)
    for v in balanced(d, k):
        inv = [D(1) / down(lambda: low[i] * low[i + v]) for i in range(size)]
        coeff = [sum((coeff[j - i] * inv[i] for i in range(j + 1)), D(0)) for j in range(size)]
    total = D(0)
    for i, c in enumerate(coeff):
        total += c * fact[2 * i + k] / down(lambda: D(2 * d) ** (2 * i + k))
    ratio = D(d) / (2 * m - 1)
    power = ratio ** (d // 2) * (ratio.sqrt().next_plus() if d % 2 else 1)
    tail = 2 * D('0.415') ** d * power * (2 * m - 1) / (d - 2)
    return total + tail


STEP = 1 / 400


def flat_kernel(u):
    """e^-u I_0(u), or the upper bound (2 pi u)^(-1/2) (1 + 1/(4u)) once u > 10^6."""
    big = u > 1e6
    small = ive(0, np.where(big, 1.0, u))
    v = np.where(big, u, 1.0)
    return np.where(big, (1 + 1 / (4 * v)) / np.sqrt(2 * np.pi * v), small)


@lru_cache(None)
def far_green(d, k):
    """Upper bound for max_{|x|>=k} G(x,0): tilted kernels and an upper Riemann sum."""
    v, r = divmod(k, d)
    groups = [(v + 1, r), (v, d - r)]
    lo, hi = max(1e-3, k / (60 * d)), max(400.0, 30 * k * k / d)
    s = lo * np.exp(STEP * np.arange(int(math.log(hi / lo) / STEP) + 2))
    a, b = s[:-1], s[1:]
    f = np.ones(len(a))
    start = 0.0
    for x, c in groups:
        if c == 0:
            continue
        if x == 0:
            f *= flat_kernel(a) ** c
            continue
        t = np.sqrt(b * b + x * x)
        f *= (np.exp(-x * np.arcsinh(x / b) + x * x / (t + b)) * flat_kernel(np.sqrt(a * a + x * x))) ** c
        start += c * (-x * math.asinh(x / lo) + x * x / (math.hypot(lo, x) + lo))
    end = float(s[-1])
    tail = d * .415 ** d * end ** (1 - d / 2) / (d / 2 - 1)
    total = d * float(np.sum(f * (b - a))) + d * lo * math.exp(start) + tail
    return D(total * (1 + 1e-9))


@lru_cache(None)
def U(d, k):
    if k <= 4:
        return walk_green(d, k)
    if k <= 12:
        return min(walk_green(d, k), far_green(d, k))
    return far_green(d, k)


# ---------------------------------------------------------------- forks
def gaps(first, count):
    out = list(first)
    while len(out) < count:
        out.append(-(-9 * out[-1] // 5))
    return out


@lru_cache(None)
def ln_sphere(d, R):
    return ln_up(sum(2 ** i * math.comb(d, i) * math.comb(R - 1, i - 1) for i in range(1, min(d, R) + 1)))


@lru_cache(None)
def forks(d, n, first):
    """(F, I): fork entropy per site and ordered interleaf Green sum per site."""
    J = 60
    g = gaps(first, J + 1)
    R = [n - 1]
    F = D(0)
    for j in range(J):
        R.append(2 * R[-1] + g[j])
        F += ln_sphere(d, R[-1]) / 2 ** (j + 1)
    # later forks: R_{j+1} <= 2^{j+1} rho with rho the limit of R_i/2^i, S_d(R) <= (4R)^d
    rho = D(R[J]) / 2 ** J + D(g[J]) / 2 ** J * 6          # sum of g_i/2^(i+1) over i>=J, ratio < 0.91
    F += d * ((J + 4) * ln_up(2) + ln_up(rho)) / D(2) ** J
    F /= n
    top = 2 * n - 2
    I = D(0)
    for t in range(top + 1):
        count = t + 1 if t < n else 2 * n - 1 - t
        I += count * U(d, g[0] + min(t, 60))
    I /= n
    for j in range(1, EXPLICIT):
        P = [(R[0], D(1) / 2 ** j)] + [(R[i], D(1) / 2 ** (j - i + 1)) for i in range(1, j + 1)]
        I += n * 2 ** j * sum(p * p2 * U(d, R[j + 1] - x - y) for x, p in P for y, p2 in P)
    e, c = (2, D('1.3')) if d == 4 else (3, D('3.2'))
    if g[EXPLICIT] < 4 * d:
        raise ArithmeticError('tail range')
    ratio = 2 / down(lambda: D('1.8') ** e)
    I += n * 2 ** EXPLICIT * c / D(g[EXPLICIT]) ** e / down(lambda: 1 - ratio.next_plus())
    return F, I


# ---------------------------------------------------------------- closed contacts
def grounding(d, b_lo, z):
    """Lower bound for chi.  Every smaller chi in [0,1] is admissible as well."""
    M = 2 * d
    best = D(1)
    with localcontext() as c:
        c.rounding = ROUND_FLOOR
        t_hi = exp_up(b_lo) - 1
        t_hi = t_hi.next_plus()
        for k in range(2, M + 1):
            for s in range(k):
                need = k * k - k - 2 * s
                if need <= 0:
                    continue
                delta = k * b_lo - ln_up(up(lambda: 1 + k * t_hi + s * t_hi * t_hi))
                lam = min(D(1), max(D(0), delta / (b_lo.next_plus() * z * k).next_plus()))
                best = min(best, (2 * lam - (lam * lam).next_plus()) * k * k / need)
    return max(D(0), best)


# ---------------------------------------------------------------- weighted leaf count
def leaf(d, n, rho, tau, step_costs):
    """ln of the weighted number of leaf words, upper bound.

    A[s][h]: next words after a straight (or first) step of sign s at height h.
    B[s][u][h]: after a turn of sign s whose penultimate step had sign u.
    """
    inf = CAP + 1
    one = [D(0)] + [D(1)] * inf
    A = [one[:], one[:]]
    B = [[one[:], one[:]], [one[:], one[:]]]
    log = D(0)
    for j in range(n - 2, 0, -1):
        extra = 3 * (exp_up(tau * max(0, (j - 1) // 2)) - 1)
        nA = [[D(0)] * (inf + 1) for _ in range(2)]
        nB = [[[D(0)] * (inf + 1) for _ in range(2)] for _ in range(2)]
        big = D(0)
        for h in range(1, inf + 1):
            nh = (inf if h >= CAP else h + 1, inf if h == inf else h - 1)
            for s in range(2):
                straight = A[s][nh[s]]
                turn = [B[t][s][nh[t]] for t in range(2)]
                peak = max(A[0][nh[0]], A[1][nh[1]] if s == 1 else D(0), *turn)
                base = straight + (d - 1) * (turn[0] + turn[1]) + extra * peak
                nA[s][h] = base
                for u in range(2):
                    # reversing the penultimate step has sign 1-u and closes three sides of a square
                    t = 1 - u
                    nB[s][u][h] = straight + (d - 2 + rho) * turn[t] + (d - 1) * turn[u] + extra * peak
                big = max(big, base)
        scale = big
        A = [[x / scale for x in r] for r in nA]
        B = [[[x / scale for x in r] for r in q] for q in nB]
        log += ln_up(scale)
    return log + step_costs + ln_up(d * A[0][1])


def row(d, q, n, z, first):
    z = D(z)
    M = 2 * d
    one_a = D(q - 1) / q                         # a, up
    a_lo = down(lambda: D(q - 1) / q)
    lq_up, lq_lo = ln_up(q), ln_dn(q)
    b_up, b_lo = lq_up / down(lambda: a_lo * d), down(lambda: lq_lo / up(lambda: one_a * d))
    ln_p = ln_up((1 - exp_dn(-b_up)).next_plus())
    U1, U2, U3, U4 = (U(d, k) for k in range(1, 5))
    if not U2 >= U3 >= U4:
        raise ArithmeticError(('order', d))
    chi = grounding(d, b_lo, z)
    e2 = (1 - chi) * U2 + chi * U3
    k2 = 2 * lq_up * z * z
    xi = U1 * (1 + chi * (1 + D(1) / M)) + e2 - down(lambda: U3 + U4)
    rho_ln = k2 * xi - b_lo
    if rho_ln > 0:
        raise ArithmeticError(('chord', d, q, rho_ln))
    rho = exp_up(rho_ln)
    tau = k2 * (e2 - U4)
    pairs = k2 * U1 + sum((k2 * (U1 + U2 + (j // 2) * U3 + max(0, (j - 1) // 2) * U4)
                           for j in range(1, n - 1)), D(0))
    F, I = forks(d, n, first)
    keep = down(lambda: 1 - D(1) / n)
    field = down(lambda: 2 * ETA * z)
    rate = keep * ln_p - down(lambda: lq_lo * field) + lq_up * z * z * (1 + U1 + I)
    rate += leaf(d, n, rho, tau, pairs) / n + F
    # endpoint beta=0: no Green weights and no gain from the direction of the leaf
    zero = keep * ln_p - lq_lo + (ln_up(M) + (n - 2) * ln_up(M - 1)) / n + F
    # derivative in log q at fixed n, z, gaps and chi, uniformly for larger q
    phi = (q * lq_up - q + 1) / D((q - 1) ** 2)
    slack = max(D(0), 2 * z * z * xi - down(lambda: (1 - phi) / d))
    mu = (U1 + sum((U1 + U2 + (j // 2) * U3 + max(0, (j - 1) // 2) * e2 for j in range(1, n - 1)), D(0))) / n
    slope = 1 / (down(lambda: a_lo * d * (exp_dn(b_lo) - 1))) - field + z * z * (1 + U1 + I + 2 * mu) + slack
    stay = down(lambda: ETA * z * lq_lo)
    ok = rate < 0 and zero < 0 and slope < 0 and stay >= 1 and 2 * d * z * z * xi <= 1
    return dict(d=d, q=q, n=n, z=z, gaps='-'.join(map(str, first)), chi=chi, F=F, I=I, rho=rho, rate=rate,
                zero=zero, slope=slope, stay=stay, ok=ok)


def show(r):
    """Upper bounds are printed rounded up, the lower bounds chi and stay rounded down."""
    unit = D('0.00001')
    vals = [r['d'], r['q'], r['n'], r['z'], r['gaps']]
    for key in ('chi', 'F', 'I', 'rho', 'rate', 'zero', 'slope', 'stay'):
        vals.append(r[key].quantize(unit, ROUND_FLOOR if key in ('chi', 'stay') else ROUND_CEILING))
    print(*vals, 'PASS' if r['ok'] else 'FAIL', flush=True)


if __name__ == '__main__':
    table = list(csv.DictReader(open(Path(__file__).with_name('rows.csv'))))
    want = set(map(int, sys.argv[1:]))
    print('d q n z gaps chi F I rho rate zero slope stay')
    good = True
    for t in table:
        if want and int(t['d']) not in want:
            continue
        r = row(int(t['d']), int(t['q']), int(t['n']), t['z'], tuple(map(int, t['gaps'].split('-'))))
        show(r)
        good &= r['ok']
    sys.exit(0 if good else 1)
