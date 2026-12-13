from fractions import Fraction as Fr
from interval_tools import aff, ev, add, scal, sub, pos, binom2
from audit_budget_interval import AffLevel, check_I2, check_I3, check_I4


class BridgeLevel(AffLevel):
    def __init__(self, i, g_lo, g_hi):
        self.glo, self.ghi = Fr(g_lo), Fr(g_hi)
        self.gpar = aff(g_lo, Fr(g_hi) - Fr(g_lo))
        E = scal(Fr(1, 2), self.gpar)
        k_lo = pos(1 - 3 * (Fr(g_lo) / 2))
        k_hi = pos(1 - 3 * (Fr(g_hi) / 2))
        self.kappa = (k_lo, k_hi - k_lo)
        self.Lam = sub(sub(aff(5), scal(6, self.gpar)), self.kappa)
        self.LstarA = add(aff(3), scal(5, E))
        super().__init__(11, i, 4, 7, Fr(41, 6), 6 + Fr(g_lo), 6 + Fr(g_hi),
                         T=i + 1, Lstar=0, fourth=(i == 4))


    def B(self, v):
        v = Fr(v)
        return sub(add(scal(v, sub(self.dp, aff(1))), aff(binom2(v))), self.kappa)

    def Delta(self, r):
        n = self.n
        return sub(sub(aff(binom2(n) - binom2(n - r)), scal(r, self.W)), self.Lam)

    def G_end(self, a, b0, x):
        key = (a, b0, x)
        if key in self._G:
            return self._G[key]
        if a == 0:
            val = Fr(0)
        else:
            val = None
            for l in (2, 3, 4):
                c = a - l
                if c < 0 or c == 1:
                    continue
                prev = self.G_end(c, b0, x)
                if prev is None:
                    continue
                cand = prev + pos(ev(self.y(a - 1), x) - c - b0)
                val = cand if val is None or cand > val else val
        self._G[key] = val
        return val


def check_I1_bridge(L, fails):
    for x in (Fr(0), Fr(1)):
        rho, H, Y, W, J, Ls = (ev(f, x) for f in (L.rho, L.H, L.Y, L.W, L.J, L.LstarA))
        conds = [2 * rho > 0, H > 2 * rho, Y < min(Ls, L.T + 1), L.T + 1 < W,
                 W - L.i + 1 >= 2 * rho]
        for t in range(1, L.i):
            conds.append(ev(L.B(L.i - t), x) + t * pos(J - 2) < (L.n - t - 3) * rho)
        if not all(conds):
            fails.append(("I1", L.i, x, conds))


def run():
    levels = [BridgeLevel(i, lo, hi) for (lo, hi) in ((Fr(16, 25), Fr(2, 3)), (Fr(2, 3), Fr(17, 21)))
              for i in (2, 3, 4)]

    for L in levels:
        direct = add(sub(scal(L.n, L.W), aff(binom2(L.n))), L.Lam)
        assert L.F == direct, (L.i, L.F, direct)
        assert ev(L.Lam, Fr(0)) == 5 - 6 * L.glo - pos(1 - 3 * L.glo / 2)

    raw = []
    for L in levels:
        mult = (lambda t, L=L: (L.n - t - 3) if t < L.T else (L.n - L.T - 4))
        check_I2(L, raw, mult=mult)
        check_I3(L, raw, ranked=L.n - L.T - 4)
    unsettled = sorted({("I2", f[2], f[3], f[4]) if f[0] == "I2" else ("I3", f[2], f[3])
                        for f in raw})
    print("comparisons not settled automatically:", unsettled)

    fails = []
    p2 = v3 = p4 = 0
    for L in levels:
        check_I1_bridge(L, fails)
        mult = (lambda t, L=L: (L.n - t - 3) if t < L.T else (L.n - L.T - 4))
        p2 += check_I2(L, fails, mult=mult, skip={(4, 4, 5)})
        v3 += check_I3(L, fails, ranked=L.n - L.T - 4, skip={(2, 2)})
        p4 += check_I4(L, fails)
    print(f"levels {len(levels)}, (I2) rate points {p2}, (I3) vertices {v3}, "
          f"(I4) nonempty final premises {p4}, failures {len(fails)}")
    for f in fails[:20]:
        print("  FAIL", f)
    ok = not fails and unsettled == [("I2", 4, 4, 5), ("I3", 2, 2)]
    print("Two exceptional cases identified; all other comparisons strict:", ok)
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if run() else 1)
