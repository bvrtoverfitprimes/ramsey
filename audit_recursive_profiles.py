import sys
from fractions import Fraction as Fr
from math import floor, ceil
from profiles import Level, pos, binom2, row_params


def group_costs_forward(L, amax, b0):
    best = [None] * (amax + 1)
    best[0] = Fr(0)
    for c in range(0, amax + 1):
        if best[c] is None:
            continue
        for l in range(2, amax - c + 1):
            v = best[c] + pos(L.y(c + l - 1) - c - b0)
            if best[c + l] is None or v > best[c + l]:
                best[c + l] = v
    return best


def compositions(a):
    if a == 0:
        yield ()
        return
    for f in range(2, a + 1):
        for rest in compositions(a - f):
            yield (f,) + rest


def singleton_sum(Z, a, t):
    top = min(t - 1, ceil(Z - 2) - 1)
    if top < a:
        return Fr(0)
    m = top - a + 1
    return m * (Z - 2) - Fr((a + top) * m, 2)


def audit_level(L, Pf, Nf):
    i, n, T, s = L.i, L.n, L.T, L.s
    S = lambda a, t, Z: Pf[a] + singleton_sum(Z, a, t)
    fails = []

    for name, val, strict in (("2rho>0", 2 * L.rho, True), ("H>2rho", L.H - 2 * L.rho, True),
                              ("Y<min(L*,T+1)", min(L.Lstar, T + 1) - L.Y, True),
                              ("T+1<w", L.w - T - 1, True), ("w-i+1>=2rho", L.w - i + 1 - 2 * L.rho, False)):
        if (val <= 0) if strict else (val < 0):
            fails.append(("I1", name, val))
    for t in range(0, i):
        if not L.B(i - t) + t * pos(L.J - 2) < (n - t - 3) * L.rho:
            fails.append(("I1", t))

    for t in range(0, T + 1):
        for a in range(0, t + 1):
            if a == 1:
                continue
            ya = L.J + min(a, i - 1)
            rate = pos(min(L.rho, (L.w - t) / 2, (L.g - min(t, i - 1) - pos(t - ya)) / 2))
            if not L.B(i - t) + S(a, t, ya) < (n - t - 3) * rate:
                fails.append(("I2", a, t))

    R = n - T - 1
    DR = R * (L.ell - L.d) - binom2(R + 1)
    npoints = 0
    for a in range(0, T + 1):
        if a == 1:
            continue
        z = T + 1 - a
        ya = L.J + min(a, i - 1)
        lo, hi = min(s - 1, ya), ya
        first = lambda Z: (n - T - 3) * min(pos(Z - s + 1), (L.w - T) / 2) - L.B(i - T) - S(a, T, Z)
        second = lambda Z: DR - (Nf[a] + z * pos(Z - a) - binom2(z))
        pts = {lo, hi}
        for kn in [Fr(s - 1), s - 1 + (L.w - T) / 2, Fr(a)] + [Fr(v + 2) for v in range(a, T)]:
            if lo <= kn <= hi:
                pts.add(kn)
        pts = sorted(pts)
        cross = set()
        for z0, z1 in zip(pts, pts[1:]):
            h0, h1 = first(z0) - second(z0), first(z1) - second(z1)
            if h0 * h1 < 0:
                cross.add(z0 + (z1 - z0) * h0 / (h0 - h1))
        for Z in sorted(set(pts) | cross):
            npoints += 1
            if not (first(Z) > 0 or second(Z) > 0):
                fails.append(("I3", a, Z))

    sig0 = (6 + 2 * L.rho - Fr(17, 14) - Fr(7, 9)) if (L.k == 11 and i == 4) else binom2(i)
    for a in range(T + 1, n + 1):
        for zz in range(0, n - a + 1):
            r = n - a - zz
            Sigma = L.F - (n - r) * L.V
            if Sigma >= sig0:
                if r < i:
                    fails.append(("I4-premise", a, zz, r))
                left = min(Nf[a], L.Y + (1 + Fr(zz - 2, a)) * Sigma) - binom2(zz)
                if not left < r * (L.ell - L.d) - binom2(r + 1):
                    fails.append(("I4", a, zz, r))
    return fails, npoints


def run(smax=47):
    total_fail, nlev, npts = [], 0, 0
    for k in range(10, 3 * smax + 4):
        q, row, s, ell, beta = row_params(k)
        if q < 3 or s > smax:
            continue
        for i in range(2, s + 1):
            L = Level(k, i)
            amax = L.n
            Pf = group_costs_forward(L, amax, 2)
            Nf = group_costs_forward(L, amax, 0)
            for a in range(0, amax + 1):
                if a == 1:
                    continue
                assert Pf[a] == L.P(a) and Nf[a] == L.Nn(a), (k, i, a)
                if a <= 18 and s <= 8:
                    for b0, ref in ((2, Pf[a]), (0, Nf[a])):
                        bf = max(sum(pos(L.y(sum(c[:j]) + c[j] - 1) - sum(c[:j]) - b0)
                                     for j in range(len(c))) for c in compositions(a))
                        assert bf == ref, (k, i, a, b0)
            f, np_ = audit_level(L, Pf, Nf)
            nlev += 1
            npts += np_
            total_fail += [(k, i) + x for x in f]
    print(f"levels audited: {nlev}; (I3) evaluation points: {npts}; failures: {len(total_fail)}")
    for x in total_fail[:20]:
        print("FAIL", x)
    return not total_fail


if __name__ == "__main__":
    ok = run(int(sys.argv[1]) if len(sys.argv) > 1 else 47)
    print("audit passed:", ok)
    raise SystemExit(0 if ok else 1)
