import sys
from fractions import Fraction as Fr
from profiles import Level, pos, binom2, floor100


def sigma0(L):
    if L.k == 11 and L.i == 4:
        return 6 + 2 * L.rho - Fr(17, 14) - Fr(7, 9)
    return binom2(L.i)


def test_I1(L):
    i, n = L.i, L.n
    margins = [2 * L.rho,
               L.H - 2 * L.rho,
               min(L.Lstar, L.T + 1) - L.Y,
               L.w - (L.T + 1),
               (L.w - i + 1) - 2 * L.rho]
    for t in range(1, i):
        margins.append((n - t - 3) * L.rho - L.B(i - t) - t * pos(L.J - 2))
    return min(margins)


def test_I1_t0(L):
    return (L.n - 3) * L.rho - L.B(L.i)


def test_I2(L, include_t0=False):
    best = None
    for t in range(0 if include_t0 else 1, L.T + 1):
        for a in range(0, t + 1):
            if a == 1:
                continue
            m = (L.n - t - 3) * L.dat(a, t) - L.B(L.i - t) - L.S(a, t, L.y(a))
            if best is None or m < best:
                best = m
    return best


def first_margin_I3(L, a, Z):
    return (L.n - L.T - 3) * min(pos(Z - L.s + 1), (L.w - L.T) / 2) \
        - L.B(L.i - L.T) - L.S(a, L.T, Z)


def second_margin_I3(L, a, Z, Delta_R=None):
    z = L.T + 1 - a
    R = L.n - L.T - 1
    if Delta_R is None:
        Delta_R = L.Delta(R)
    return Delta_R - (L.Nn(a) + z * pos(Z - a) - binom2(z))


def test_I3(L, cases=None):
    best = None
    T, n = L.T, L.n
    R = n - T - 1
    for a in range(0, T + 1):
        if a == 1:
            continue
        z = T + 1 - a
        ya = L.y(a)
        Lw = min(L.s - 1, ya)
        D = L.Delta(R) + binom2(z) - L.Nn(a)
        if D - z * pos(ya - a) > 0:
            m = D - z * pos(ya - a)
        else:
            Z0 = Lw if D <= z * pos(Lw - a) else a + D / z
            m = min(first_margin_I3(L, a, Z0), first_margin_I3(L, a, ya))
            if cases is not None and first_margin_I3(L, a, Lw) <= 0:
                cases.append((L.k, L.i, a))
        if best is None or m < best:
            best = m
    return best


def test_I4(L):
    best = None
    s0 = sigma0(L)
    n, T = L.n, L.T
    for a in range(T + 1, n + 1):
        for z in range(0, n - a + 1):
            r = n - a - z
            Sigma = L.F - (n - r) * L.V
            if Sigma < s0:
                continue
            if r < L.i:
                raise AssertionError(f"premise holds with r < i at k={L.k} i={L.i} a={a} z={z}")
            left = min(L.Nn(a), L.Y + (1 + Fr(z - 2, a)) * Sigma) - binom2(z)
            m = L.Delta(r) - left
            if best is None or m < best:
                best = m
    return best


def run(kmin=10, kmax=19, verbose=True):
    rows = {"(I1)": [], "(I2)": [], "(I3)": [], "(I4)": []}
    cases = []
    nlevels = 0
    all_ok = True
    ks = list(range(kmin, kmax + 1))
    for k in ks:
        s = Level(k, 2).s
        m1 = m2 = m3 = m4 = None
        for i in range(2, s + 1):
            L = Level(k, i)
            nlevels += 1
            assert test_I1_t0(L) == Fr(L.n - 3, 100 * L.s ** 3)
            a1, a2, a3, a4 = test_I1(L), test_I2(L), test_I3(L, cases), test_I4(L)
            m1 = a1 if m1 is None else min(m1, a1)
            m2 = a2 if m2 is None else min(m2, a2)
            m3 = a3 if m3 is None else min(m3, a3)
            if a4 is not None:
                m4 = a4 if m4 is None else min(m4, a4)
        for name, m in (("(I1)", m1), ("(I2)", m2), ("(I3)", m3), ("(I4)", m4)):
            if m is not None and m <= 0:
                all_ok = False
            rows[name].append("--" if m is None else str(floor100(m)))
    if verbose:
        print("levels:", nlevels)
        print("k    " + " ".join(f"{k:>5}" for k in ks))
        for name, vals in rows.items():
            print(f"{name} " + " ".join(f"{v:>5}" for v in vals))
        print("cases (k, i, a) with first margin at L nonpositive and second failing at y(a):")
        print(cases)
        print("all margins strictly positive:", all_ok)
    return rows, cases, all_ok


if __name__ == "__main__":
    args = [int(x) for x in sys.argv[1:]]
    _, _, ok = run(*args)
    raise SystemExit(0 if ok else 1)
