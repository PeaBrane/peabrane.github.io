"""Interval check of the constants in "Counting cuts of the cubic lattice with spanning trees".

1. Upper bounds for h_d and exp(h_d/(d-1)), from
       h_d = log(2d) - sum_{k>=1} p_{2k}/(2k),
   where p_{2k} is the return probability of simple random walk on Z^d. The sum is truncated, which
   can only increase the bound. The p_{2k} are exact rationals.
2. The growth rate per edge that follows from the generating function of Balister and Bollobas
   (Comm. Math. Phys. 273, proof of Theorem 6), which converges at X_c(Y)^(1/d) Y for 0 < Y < 1. Any Y
   gives an upper bound. The values below are close to the best ones.
3. The conditions of the Potts criterion for d=3, q=157 and d=4, q=222.

Every comparison uses mpmath interval arithmetic. The script stops at the first failed comparison."""
from fractions import Fraction
from math import comb

from mpmath import iv, mp

iv.prec = 100
mp.dps = 12


def entropy_upper(d, terms):
    walks = [1] + [0] * terms  # closed walks of length 2k in j dimensions
    for _ in range(d):
        walks = [sum(comb(2 * k, 2 * j) * comb(2 * j, j) * walks[k - j] for j in range(k + 1))
                 for k in range(terms + 1)]
    total = iv.log(iv.mpf(2 * d))
    for k in range(1, terms + 1):
        r = Fraction(walks[k], (2 * d) ** (2 * k) * 2 * k)
        total -= iv.mpf(r.numerator) / r.denominator
    return total


def need(name, small, large):
    if not small.b < large.a:
        raise SystemExit(f"FAILED {name}: {small} < {large}")
    print(f"  {name}: {mp.nstr(mp.mpf(small.b), 9)} < {mp.nstr(mp.mpf(large.a), 9)}")


def f(s, k):
    return iv.log((1 + s) / (1 - s)) if k == 0 else -iv.log(1 - s ** k)


def balister_bollobas(d, Y):
    Y = iv.mpf(Y)
    kappa = 1 + 4 * Y / (1 - Y)
    inverse = kappa * iv.mpf(2 * d - 2) ** (2 * d - 2) / iv.mpf(2 * d - 3) ** (2 * d - 3)
    return iv.exp(iv.log(inverse) / d) / Y


def potts(d, Q, K, s, t, c, m0, gamma, rho):
    print(f"Potts d={d} Q={Q} K={K} s={s} t={t} c={c} m0={m0} gamma={gamma} rho={rho}")
    K, s, t, c, gamma, rho = (iv.mpf(v) for v in (K, s, t, c, gamma, rho))
    one = iv.mpf(1)
    B = K * K * iv.exp(2 * c)
    x = iv.exp((1 - one / Q) * iv.log(B))
    y = x / (1 + (x - 1) / Q)
    print("  B, x, y:", *(mp.nstr(mp.mpf(v.mid), 8) for v in (B, x, y)))
    for k in range(d):
        need(f"slope k={k} < t", (f(s, k) - f(s, d)) / (d - k), t)
    need("d(log B+B-1) < Q", d * (iv.log(B) + B - 1), iv.mpf(Q))
    need("e^t < s^2 x", iv.exp(t), s * s * x)
    need("e^t < y", iv.exp(t), y)
    need("y^d < Q(1-s^d)", y ** d, Q * (1 - s ** d))
    need("density < rho", one / Q + iv.mpf("0.001") * (1 - one / Q), rho)
    need("4e exp(-(1-gamma)c m0) < 1", 4 * iv.e * iv.exp(-(1 - gamma) * c * m0), one)
    power = iv.mpf(d) / (d - 1)
    side = iv.mpf(m0) / (2 * d)
    small_holes = rho * (1 + (1 - one / d) * iv.exp(iv.log(side) / (d - 1)))
    first = iv.exp(power * iv.log(side) - gamma * c * m0)
    ratio = iv.exp(power / m0 - gamma * c)
    need("holes < 1", small_holes + first / (1 - ratio), one)


rates = {}
for d in (2, 3, 4, 5, 6, 8, 10, 20):
    h = entropy_upper(d, 200)
    rates[d] = iv.exp(h / (d - 1))
    print(f"d={d}: h_d < {mp.nstr(mp.mpf(h.b), 9)}, exp(h_d/(d-1)) < {mp.nstr(mp.mpf(rates[d].b), 9)}")
for d, Y in ((3, "0.70"), (4, "0.77"), (5, "0.81"), (6, "0.84"), (8, "0.88"), (10, "0.90"), (20, "0.95")):
    bound = balister_bollobas(d, Y)
    print(f"d={d}: Balister-Bollobas rate with Y={Y} < {mp.nstr(mp.mpf(bound.b), 6)}")
need("exp(kappa_3) < 2.308755", rates[3], iv.mpf("2.308755"))
need("exp(kappa_4) < 1.947546", rates[4], iv.mpf("1.947546"))
potts(3, 157, "2.308755", "0.5139", "0.33008", "0.0002", 225000, "0.75", "0.0075")
potts(4, 222, "1.947546", "0.6026", "0.31328", "0.00015", 300000, "0.75", "0.006")
print("all comparisons hold")
