from fractions import Fraction as Fr
from math import floor
from profiles import Level, pos, binom2, row_params


def levels_pair(k, i):
    q = row_params(k)[0]
    e = Fr(1, q * (4 * q + 2))
    return Level(k, i), Level(k, i, omega=e), e


def Delta_hat(L0, r, om):
    return L0.Delta(r) - (L0.ell - 1 - r) * om


def I1(L0, Le):
    i, n = L0.i, L0.n
    rho_lo = min(L0.rho, Le.rho)
    rho_hi = max(L0.rho, Le.rho)
    H_lo = min(L0.H, Le.H)
    w_lo = min(L0.w, Le.w)
    Y_hi = max(L0.Y, Le.Y)
    J_hi = max(L0.J, Le.J)
    m = [2 * rho_lo, H_lo - 2 * rho_hi, min(L0.Lstar, L0.T + 1) - Y_hi,
         w_lo - (L0.T + 1), (w_lo - i + 1) - 2 * rho_hi]
    for t in range(1, i):
        Bmax = max(L0.B(i - t), Le.B(i - t))
        m.append((n - t - 3) * rho_lo - Bmax - t * pos(J_hi - 2))
    return min(m)


def I2(L0, Le):
    best = None
    i, n = L0.i, L0.n
    for t in range(1, L0.T + 1):
        Bmax = max(L0.B(i - t), Le.B(i - t))
        for a in range(0, t + 1):
            if a == 1:
                continue
            y_hi, y_lo = L0.y(a), Le.y(a)
            rate = pos(min(min(L0.rho, Le.rho), (min(L0.w, Le.w) - t) / 2,
                           (min(L0.g, Le.g) - min(t, i - 1) - pos(t - y_lo)) / 2))
            cost = L0.S(a, t, y_hi)
            m = (n - t - 3) * rate - Bmax - cost
            best = m if best is None or m < best else best
    return best


def I3(L0, Le, e):
    best = None
    T, n, s, i = L0.T, L0.n, L0.s, L0.i
    R = n - T - 1
    w_lo = min(L0.w, Le.w)
    BT = max(L0.B(i - T), Le.B(i - T))
    DR = min(Delta_hat(L0, R, Fr(0)), Delta_hat(L0, R, e))

    def first(a, Z):
        return (n - T - 3) * min(pos(Z - s + 1), (w_lo - T) / 2) - BT - L0.S(a, T, Z)

    for a in range(0, T + 1):
        if a == 1:
            continue
        z = T + 1 - a
        ya = L0.y(a)
        Lw = min(s - 1, ya)
        D = DR + binom2(z) - L0.Nn(a)
        if D - z * pos(ya - a) > 0:
            m = D - z * pos(ya - a)
        else:
            Z0 = Lw if D <= z * pos(Lw - a) else a + D / z
            m = min(first(a, Z0), first(a, ya))
        best = m if best is None or m < best else best
    return best


def sigma0_hat(L):
    if L.k == 11 and L.i == 4:
        return 6 + 2 * L.rho - L.B(3) / 7 - L.B(2) / 6
    return binom2(L.i)


def Sigma_hat(L, r, om):
    return L.F - (L.n - r) * L.V


def I4(L0, Le, e):
    disc = None
    concl = None
    n, T, i = L0.n, L0.T, L0.i
    for a in range(T + 1, n + 1):
        for z in range(0, n - a + 1):
            r = n - a - z
            g0 = sigma0_hat(L0) - Sigma_hat(L0, r, Fr(0))
            ge = sigma0_hat(Le) - Sigma_hat(Le, r, e)
            mn = min(g0, ge)
            if mn > 0:
                disc = mn if disc is None or mn < disc else disc
                continue
            if r < i:
                raise AssertionError(("premise with r < i", L0.k, i, a, z))
            Sig_hi = max(Sigma_hat(L0, r, Fr(0)), Sigma_hat(Le, r, e))
            Dr = min(Delta_hat(L0, r, Fr(0)), Delta_hat(L0, r, e))
            left = min(L0.Nn(a), L0.Y + (1 + Fr(z - 2, a)) * Sig_hi) - binom2(z)
            m = Dr - left
            concl = m if concl is None or m < concl else concl
    return disc, concl


def run(verbose=True):
    ks = list(range(10, 20))
    rows = {k: [None] * 5 for k in ks}
    ok = True
    for k in ks:
        s = Level(k, 2).s
        for i in range(2, s + 1):
            L0, Le, e = levels_pair(k, i)
            vals = [I1(L0, Le), I2(L0, Le), I3(L0, Le, e)] + list(I4(L0, Le, e))
            for idx, v in enumerate(vals):
                if v is None:
                    continue
                if v <= 0:
                    ok = False
                cur = rows[k][idx]
                rows[k][idx] = v if cur is None or v < cur else cur
    if verbose:
        names = ["(I1)", "(I2)", "(I3)", "(I4) discard", "(I4) conclusion"]
        print("k               " + " ".join(f"{k:>5}" for k in ks))
        for idx, nm in enumerate(names):
            print(f"{nm:<16}" + " ".join(f"{('--' if rows[k][idx] is None else floor(1000 * rows[k][idx])):>5}" for k in ks))
        print("all lower bounds strictly positive:", ok)
    return rows, ok


if __name__ == "__main__":
    _, ok = run()
    raise SystemExit(0 if ok else 1)
