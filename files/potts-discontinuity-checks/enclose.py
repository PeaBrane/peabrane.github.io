"""Upper enclosures for the fixed induced-path choices in the induced-path criterion."""
from decimal import Decimal as D, ROUND_CEILING, localcontext
from math import factorial
from signal import alarm


def log_upper(x):
    return D(x).ln().next_plus()


def coefficient_sum(d, k, m):
    # One coordinate contributes i steps in the negative direction and i+shift positive.
    length = m - (k + 1) // 2
    coeff = [D(1)] + [D(0)] * (length - 1)
    for axis in range(d):
        shift = int(axis < k)
        terms = [D(1) / (factorial(i) * factorial(i + shift)) for i in range(length)]
        coeff = [sum(coeff[j-i] * terms[i] for i in range(j+1)) for j in range(length)]
    return sum(c * factorial(2*i+k) / (2*d)**(2*i+k) for i, c in enumerate(coeff))


def green(d, k):
    m = max(40, 2*d)
    ratio = D(d) / (2*m-1)
    root = ratio.sqrt().next_plus() if d % 2 else D(1)
    scale = D(415**d * d**(d//2)) / (1000**d * (2*m-1)**(d//2))
    tail = 2 * scale * (2*m-1) * root / (d-2)
    return coefficient_sum(d, k, m) + tail


def _row(d):
    n = 14 if d == 4 else 22 if d == 5 else d*d
    M = 2*d
    u, v, w, x = (green(d, k) for k in range(1, 5))
    axial = (u + (M-1)*w) / M
    even = max(x, *((((M-t)**2 - M + 2*t)*x + (M-2*t)*vt) / M**2
                    for t, vt in [(1, axial), (2, v)]))
    # Form all ordered pair multiplicities as integers before division.
    a = 2*n - 2
    b = 2*n - 4
    c = 2*(n*n//4) - a
    e = n*(n-1) - a - b - c
    g = 1 + u + (a*u + b*v + c*w + e*even) / n
    power, factor, gap = (2, D('1.3'), 6*d) if d == 4 else (3, D('3.2'), 3*d)
    r = 2*(n-1) + 4*d
    first = (D(1)/(4*d)**power + D(2)/(4*d+n-1)**power + D(1)/r**power)/4
    rest = D(2 * 100**power) / ((198**power - 2*100**power) * gap**power)
    g += factor*n*(first + rest)
    lam = (M-2 + D((M-2)**2+4).sqrt().next_plus()) / 2
    leaf = log_upper(M*(M-1)) + (n-3)*log_upper(lam)
    fork = d*log_upper(2) - D(factorial(d-1)).ln().next_minus()
    fork += (d-1)*log_upper(2*(r + gap + D(d)/3))
    H = (leaf + fork) / n
    cost = g*H / D('.998001')
    q = int(cost.exp().next_plus()) + 1
    if not clears(cost, q):
        raise ArithmeticError((d, n, q))
    return (d, n, u, v, w, x, g, H, cost, q)


def clears(cost, q):
    return cost < D(q).ln().next_minus()


if __name__ == '__main__':
    alarm(55)
    with localcontext() as ctx:
        ctx.prec = 45
        ctx.rounding = ROUND_CEILING
        if clears(D('1.1'), 3) or clears(D(0), 1) or not clears(D('1.09'), 3):
            raise ArithmeticError("threshold control")
        print("d n U1 U2 U3 U4 g H cost q")
        for dim in range(4, 40):
            print(*_row(dim))
