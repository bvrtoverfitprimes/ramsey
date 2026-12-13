from fractions import Fraction as Fr


def aff(c0, c1=0):
    return (Fr(c0), Fr(c1))


def ev(f, x):
    return f[0] + f[1] * x


def add(*fs):
    return (sum(f[0] for f in fs), sum(f[1] for f in fs))


def scal(c, f):
    return (c * f[0], c * f[1])


def sub(f, g):
    return (f[0] - g[0], f[1] - g[1])


def chord(v0, v1):
    return (Fr(v0), Fr(v1) - Fr(v0))


def pos(x):
    return x if x > 0 else Fr(0)


def binom2(x):
    return Fr(x) * (Fr(x) - 1) / 2


def zero_in_open_unit(f):
    if f[1] == 0:
        return None
    x = -f[0] / f[1]
    return x if 0 < x < 1 else None


def interval_ge(f, lo=Fr(0), hi=Fr(1)):
    if f[1] == 0:
        return (lo, hi) if f[0] >= 0 else None
    x0 = -f[0] / f[1]
    if f[1] > 0:
        a, b = max(lo, x0), hi
    else:
        a, b = lo, min(hi, x0)
    return (a, b) if a <= b else None


def polygon_vertices(lines_ineq, lines_eq=()):
    cons = list(lines_ineq) + list(lines_eq)
    pts = set()
    for p in range(len(cons)):
        for q in range(p + 1, len(cons)):
            A1, B1, C1 = cons[p]
            A2, B2, C2 = cons[q]
            det = A1 * B2 - A2 * B1
            if det == 0:
                continue
            x = (B1 * C2 - B2 * C1) / det
            Z = (A2 * C1 - A1 * C2) / det
            if all(A * x + B * Z + C >= 0 for A, B, C in lines_ineq) and \
               all(A * x + B * Z + C == 0 for A, B, C in lines_eq):
                pts.add((x, Z))
    return pts
