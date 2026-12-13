import sys
from fractions import Fraction as Fr
from interval_tools import (aff, ev, add, scal, sub, chord, pos, binom2,
                            zero_in_open_unit, interval_ge, polygon_vertices)
from profiles import row_params


class AffLevel:
    def __init__(self, k0, i, s, ell, beta, sig_lo, sig_hi, T, Lstar, fourth=False):
        self.k0, self.i, self.s, self.ell, self.beta = k0, i, s, ell, Fr(beta)
        self.n, self.j, self.T, self.Lstar = ell + i, s - i, T, Fr(Lstar)
        self.sigma = aff(sig_lo, Fr(sig_hi) - Fr(sig_lo))
        self.dp = sub(self.sigma, aff(s))
        self.W = add(self.dp, aff(i))
        self.pert = Fr(1, 100 * s ** 3)
        self.rho = add(scal(Fr(1, self.n - 3), self.B(i)), aff(self.pert))
        self.J = add(aff(self.j), self.rho)
        self.Y = add(aff(s - 1), self.rho)
        self.g = sub(scal(2, self.W), self.sigma)
        self.H = add(aff(i + 1 - s), self.dp)
        self.F = add(self.B(i), self.g)
        self.V = sub(self.W, self.Y)
        self.d_ref = Fr(beta) - s
        self.fourth = fourth
        self._G = {}

    def B(self, v):
        v = Fr(v)
        return add(scal(v, sub(self.dp, aff(1))), aff(binom2(v)))

    def Delta(self, r):
        r = Fr(r)
        base = r * (self.ell - self.d_ref) - binom2(r + 1)
        return add(aff(base), scal(self.ell - 1 - r, sub(self.sigma, aff(self.beta))))

    def y(self, a):
        return add(self.J, aff(min(a, self.i - 1)))

    def G_end(self, a, b0, x):
        key = (a, b0, x)
        if key in self._G:
            return self._G[key]
        if a == 0:
            val = Fr(0)
        else:
            val = None
            for c in range(0, a - 1):
                if c == 1:
                    continue
                cand = self.G_end(c, b0, x) + pos(ev(self.y(a - 1), x) - c - b0)
                val = cand if val is None or cand > val else val
        self._G[key] = val
        return val

    def Pbar(self, a):
        return chord(self.G_end(a, 2, Fr(0)), self.G_end(a, 2, Fr(1)))

    def Nbar(self, a):
        return chord(self.G_end(a, 0, Fr(0)), self.G_end(a, 0, Fr(1)))

    def sigma0(self):
        i = self.i
        if self.fourth:

            tot = add(self.rho, aff(1), scal(Fr(1, 7), self.B(3)), aff(2),
                      scal(Fr(1, 6), self.B(2)), aff(3), scal(Fr(1, 5), self.B(1)))
            return sub(scal(4, self.Y), tot)
        if self.k0 == 11 and i == 4:
            return add(aff(6), scal(2, self.rho), aff(-Fr(17, 14) - Fr(7, 9)))
        return aff(binom2(i))


def check_I1(L, fails):
    for x in (Fr(0), Fr(1)):
        rho, H, Y, W, J = (ev(f, x) for f in (L.rho, L.H, L.Y, L.W, L.J))
        conds = [2 * rho > 0, H > 2 * rho, Y < min(L.Lstar, L.T + 1), L.T + 1 < W,
                 W - L.i + 1 >= 2 * rho]
        for t in range(1, L.i):
            conds.append(ev(L.B(L.i - t), x) + t * pos(J - 2) < (L.n - t - 3) * rho)
        if not all(conds):
            fails.append(("I1", L.k0, L.i, x, conds))


def check_I2(L, fails, mult=None, skip=()):
    npts = 0
    i, n = L.i, L.n
    for t in range(0, L.T + 1):
        for a in range(0, t + 1):
            if a == 1 or (i, a, t) in skip:
                continue
            m = min(t, i - 1)
            fs = [scal(2, L.rho), sub(L.W, aff(t)), sub(L.g, aff(m)),
                  add(sub(L.g, aff(m + t)), L.y(a))]
            pts = {Fr(0), Fr(1)}
            for f in fs:
                z = zero_in_open_unit(f)
                if z is not None:
                    pts.add(z)
            ranked = (n - t - 3) if mult is None else mult(t)
            for x in sorted(pts):
                npts += 1
                rate = pos(min(ev(f, x) for f in fs)) / 2
                ya = ev(L.y(a), x)
                cost = ev(L.B(i - t), x) + ev(L.Pbar(a), x) + \
                    sum(pos(ya - v - 2) for v in range(a, t))
                if not cost < ranked * rate:
                    fails.append(("I2", L.k0, L.i, a, t, x))
    return npts


def first_excess(L, a, x, Z, ranked):
    T = L.T
    W = ev(L.W, x)
    return ev(L.B(L.i - T), x) + ev(L.Pbar(a), x) + \
        sum(pos(Z - v - 2) for v in range(a, T)) - \
        ranked * min(pos(Z - L.s + 1), (W - T) / 2)


def check_I3(L, fails, ranked=None, skip=()):
    nv = 0
    T, n, s = L.T, L.n, L.s
    R = n - T - 1
    if ranked is None:
        ranked = n - T - 3
    D = L.Delta(R)
    for a in range(0, T + 1):
        if a == 1 or (L.i, a) in skip:
            continue
        z = T + 1 - a
        y0, y1 = L.y(a)
        Nb = L.Nbar(a)
        HA = (Nb[1] - D[1], Fr(0), Nb[0] - binom2(z) - D[0])
        HB = (Nb[1] - D[1], Fr(z), Nb[0] - z * a - binom2(z) - D[0])
        box = [(Fr(1), Fr(0), Fr(0)), (Fr(-1), Fr(0), Fr(1))]
        D1 = box + [(Fr(0), Fr(1), Fr(-(s - 1))), (y1, Fr(-1), y0)]
        D2_ineq = box + [(-y1, Fr(0), Fr(s - 1) - y0)]
        D2_eq = [(-y1, Fr(1), -y0)]
        verts = set()
        for Hp in (HA, HB):
            verts |= {("D1",) + v for v in polygon_vertices(D1 + [Hp])}
            verts |= {("D2",) + v for v in polygon_vertices(D2_ineq + [Hp], D2_eq)}
        for _, x, Z in verts:
            nv += 1
            if not first_excess(L, a, x, Z, ranked) < 0:
                fails.append(("I3", L.k0, L.i, a, x, Z))
    return nv


def check_I4(L, fails):
    npre = 0
    n, T, i = L.n, L.T, L.i
    s0 = L.sigma0()
    for a in range(T + 1, n + 1):
        for z in range(0, n - a + 1):
            r = n - a - z
            Sig = sub(L.F, scal(n - r, L.V))
            prem = interval_ge(sub(Sig, s0))
            if prem is None:
                continue
            npre += 1
            if r < i:
                fails.append(("I4 premise with r < i", L.k0, i, a, z))
                continue
            Dr = L.Delta(r)
            f1 = sub(add(L.Nbar(a), aff(-binom2(z))), Dr)
            f2 = sub(add(L.Y, scal(1 + Fr(z - 2, a), Sig), aff(-binom2(z))), Dr)
            lo, hi = prem
            for f in (f1, f2):
                iv = interval_ge(f, lo, hi)
                if iv is None:
                    lo = None
                    break
                lo, hi = iv
            if lo is not None:
                fails.append(("I4", L.k0, i, a, z, (lo, hi)))
    return npre


def run_levels(levels, label):
    fails = []
    p2 = v3 = p4 = 0
    for L in levels:
        check_I1(L, fails)
        p2 += check_I2(L, fails)
        v3 += check_I3(L, fails)
        p4 += check_I4(L, fails)
    print(f"{label}: levels {len(levels)}, (I2) points {p2}, (I3) vertices {v3}, "
          f"(I4) nonempty premises {p4}, failures {len(fails)}")
    for f in fails[:20]:
        print("  FAIL", f)
    return not fails


def joined_levels():
    out = []
    for s in (4, 5, 6):
        for k0, hi in ((3 * s - 1, Fr(2 * s) - Fr(1, 2) - Fr(1, 4 * s - 2)),
                       (3 * s, Fr(2 * s) - Fr(1, s * (4 * s + 2)))):
            q, row, s_, ell, beta = row_params(k0)
            assert s_ == s
            for i in range(2, s + 1):
                out.append(AffLevel(k0, i, s, ell, beta, beta, hi, T=s + i - 3,
                                    Lstar=2 * s - 3, fourth=(k0 == 11 and i == 4)))
    return out


def nine_levels():
    out = []
    for i in (2, 3):
        out.append(AffLevel(9, i, 3, 6, Fr(27, 5), Fr(27, 5), Fr(6) - Fr(1, 42),
                            T=i + 1, Lstar=4))
    return out


def original_levels():
    out = []
    for k in range(10, 20):
        q, row, s, ell, beta = row_params(k)
        e = Fr(1, q * (4 * q + 2))
        for i in range(2, s + 1):
            out.append(AffLevel(k, i, s, ell, beta, beta - e, beta,
                                T=s + i - 3 + (1 if k == 10 else 0),
                                Lstar=(2 * s - 1 if row == 1 else 2 * s - 3)))
    return out


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "joined"
    levels = {"joined": joined_levels, "nine": nine_levels, "original": original_levels}[mode]()
    ok = run_levels(levels, mode)
    print("all comparisons strict:", ok)
    raise SystemExit(0 if ok else 1)
