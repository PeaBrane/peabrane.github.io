"""Double-precision values of the same quantities, computed another way.

Usage: direct.py [d ...]   (default: every row of rows.csv).  Needs numpy and scipy.
The Green function comes from its integral in continuous time, the spheres from a second formula, and
the leaf sum from arrays indexed by the height.  Nothing is rounded outwards, so the output is a
comparison for bounds.py and not a bound.
"""
import csv
import math
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import ive

STEP = 0.02
S = np.exp(np.arange(-14, 42, STEP))
TOP = 121           # heights from TOP on are identified


@lru_cache(None)
def kernel(m):
    """exp(-s) I_m(s) on the grid S, by its asymptotic series for large s."""
    big = S > 1e5 * max(1, m)
    out = np.empty_like(S)
    out[~big] = ive(m, S[~big])
    t, mu = S[big], 4.0 * m * m
    e = 8 * t
    series = 1 - (mu - 1) / e + (mu - 1) * (mu - 9) / (2 * e**2) - (mu - 1) * (mu - 9) * (mu - 25) / (6 * e**3)
    out[big] = series / np.sqrt(2 * np.pi * t)
    return out


@lru_cache(None)
def green(d, k):
    """Largest G(x,0) at distance k, at the balanced vector.  Leading asymptotics beyond 1500."""
    if k > 1500:
        return d * math.gamma(d / 2 - 1) / (2 * math.pi ** (d / 2)) * (k / math.sqrt(d)) ** (2 - d)
    v, r = divmod(k, d)
    return d * float(np.sum(kernel(v + 1) ** r * kernel(v) ** (d - r) * S)) * STEP


def sphere(d, R):
    return sum(math.comb(d, i) * math.comb(R - i + d - 1, d - 1) for i in range(min(d, R) + 1))


def scales(n, first, count):
    g = list(first)
    while len(g) < count:
        g.append(-(-9 * g[-1] // 5))
    R = [n - 1]
    for gap in g:
        R.append(2 * R[-1] + gap)
    return R


def shift(a, t):
    b = np.zeros_like(a)
    if t == 1:
        b[:TOP] = a[1:]
    else:
        b[1:] = a[:-1]
    b[TOP] = a[TOP]
    return b


def leaf(d, n, rho, tau):
    state = {(s, p): np.r_[0.0, np.ones(TOP)] for s in (1, -1) for p in (0, 1, -1)}
    log = 0.0
    for j in range(n - 2, 0, -1):
        extra = 3 * math.expm1(tau * ((j - 1) // 2))
        new = {}
        for s in (1, -1):
            ahead = shift(state[s, 0], s)
            turn = {t: shift(state[t, s], t) for t in (1, -1)}
            base = ahead + (d - 1) * (turn[1] + turn[-1]) + extra * np.maximum.reduce([ahead, turn[1], turn[-1]])
            for p in (0, 1, -1):
                v = base - (1 - rho) * turn[-p] if p else base.copy()
                v[0] = 0
                new[s, p] = v
        scale = max(v.max() for v in new.values())
        log += math.log(scale)
        state = {key: v / scale for key, v in new.items()}
    return log + math.log(d * state[1, 0][1])


def row(d, q, n, z, first):
    M, l, a, eta = 2 * d, math.log(q), 1 - 1 / q, .999
    b = l / (a * d)
    h1, h2, h3, h4 = (green(d, k) for k in range(1, 5))
    t, chi = math.expm1(b), 1.0
    for k in range(2, M + 1):
        for s in range(k):
            need = k * k - k - 2 * s
            if need > 0:
                lam = min(1, (k * b - math.log(1 + k * t + s * t * t)) / (b * z * k))
                chi = min(chi, (2 * lam - lam * lam) * k * k / need)
    e2 = (1 - chi) * h2 + chi * h3
    kappa = l * z * z
    xi = h1 * (1 + chi * (1 + 1 / M)) + e2 - h3 - h4
    rho = math.exp(2 * kappa * xi - b)
    R = scales(n, first, 70)
    F = sum(math.log(sphere(d, R[j + 1])) / 2 ** (j + 1) for j in range(70)) / n
    I = sum(min(i + 1, 2 * n - 1 - i) * green(d, R[1] - i) for i in range(2 * n - 1)) / n
    for j in range(1, 40):
        near = [(R[j - i], 2.0 ** -(i + 1)) for i in range(j)] + [(R[0], 2.0 ** -j)]
        I += n * 2 ** j * sum(p * p2 * green(d, R[j + 1] - x - y) for x, p in near for y, p2 in near)
        if R[j + 1] > 1e12:
            break
    allow = [(h1 + h2 + (j // 2) * h3, (j - 1) // 2) for j in range(1, n - 1)]
    pairs = 2 * kappa * (h1 + sum(c + m * h4 for c, m in allow))
    mu = (h1 + sum(c + m * e2 for c, m in allow)) / n
    zeta = (1 - 1 / n) * math.log(-math.expm1(-b))
    rate = zeta - 2 * eta * z * l + kappa * (1 + h1 + I) + (pairs + leaf(d, n, rho, 2 * kappa * (e2 - h4))) / n + F
    zero = zeta - l + (math.log(M) + (n - 2) * math.log(M - 1)) / n + F
    phi = (q * l - q + 1) / (q - 1) ** 2
    slope = 1 / (a * d * t) - 2 * eta * z + z * z * (1 + h1 + I + 2 * mu) + max(0, 2 * z * z * xi - (1 - phi) / d)
    return chi, F, I, rho, rate, zero, slope, eta * z * l


if __name__ == '__main__':
    want = set(map(int, sys.argv[1:]))
    print('d q n z gaps chi F I rho rate zero slope stay')
    for t in csv.DictReader(open(Path(__file__).with_name('rows.csv'))):
        if want and int(t['d']) not in want:
            continue
        vals = row(int(t['d']), int(t['q']), int(t['n']), float(t['z']), list(map(int, t['gaps'].split('-'))))
        print(t['d'], t['q'], t['n'], t['z'], t['gaps'], *('%.5f' % v for v in vals), flush=True)
