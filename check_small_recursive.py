from fractions import Fraction as Fr
from itertools import combinations
from profiles import Level, pos, binom2
from check_profile_certificate import first_margin_I3, second_margin_I3, test_I4


SMALL = {
    8: (3, 5, Fr(19, 4), lambda i: i, Fr(13, 4)),
    9: (3, 6, Fr(27, 5), lambda i: i + 1, Fr(4)),
}


def compositions(a, minpart=2):
    if a == 0:
        yield ()
        return
    for first in range(minpart, a + 1):
        for rest in compositions(a - first, minpart):
            yield (first,) + rest


def group_cost_bruteforce(L, a, b0):
    if a == 1:
        return None
    best = Fr(0) if a == 0 else None
    for comp in compositions(a):
        c, tot = 0, Fr(0)
        for l in comp:
            tot += pos(L.y(c + l - 1) - c - b0)
            c += l
        if best is None or tot > best:
            best = tot
    return best


def knots_I3(L, a):
    s, T = L.s, L.T
    lo, hi = min(s - 1, L.y(a)), L.y(a)
    pts = {lo, hi}

    cand = [Fr(s - 1), s - 1 + (L.w - T) / 2, Fr(a)] + [Fr(v + 2) for v in range(a, T)]
    pts |= {z for z in cand if lo <= z <= hi}
    pts = sorted(pts)

    extra = set()
    for z0, z1 in zip(pts, pts[1:]):
        f0, f1 = first_margin_I3(L, a, z0), first_margin_I3(L, a, z1)
        g0, g1 = second_margin_I3(L, a, z0), second_margin_I3(L, a, z1)
        h0, h1 = f0 - g0, f1 - g1
        if h0 * h1 < 0:
            extra.add(z0 + (z1 - z0) * h0 / (h0 - h1))
    return sorted(set(pts) | extra)


def run(verbose=True):
    out = []
    for k, i_list in ((8, [2]), (9, [2, 3])):
        s, ell, beta, Tf, Lstar = SMALL[k]
        for i in i_list:
            L = Level(k, i, s=s, ell=ell, beta=beta, T=Tf(i), Lstar=Lstar)

            for a in range(0, L.n + 1):
                for b0 in (0, 2):
                    assert L.G(a, b0) == group_cost_bruteforce(L, a, b0), (k, i, a, b0)

            elem = [2 * L.rho, L.H - 2 * L.rho, min(L.Lstar, L.T + 1) - L.Y,
                    L.w - (L.T + 1), (L.w - i + 1) - 2 * L.rho]
            assert all(x > 0 for x in elem[:4]) and elem[4] >= 0, (k, i, elem)
            last = min((L.n - t - 3) * L.rho - L.B(i - t) - t * pos(L.J - 2)
                       for t in range(0, i))

            m2 = min((L.n - t - 3) * L.dat(a, t) - L.B(i - t) - L.S(a, t, L.y(a))
                     for t in range(0, L.T + 1) for a in range(0, t + 1) if a != 1)

            m3 = None
            for a in range(0, L.T + 1):
                if a == 1:
                    continue
                for Z in knots_I3(L, a):
                    v = max(first_margin_I3(L, a, Z), second_margin_I3(L, a, Z))
                    m3 = v if m3 is None else min(m3, v)
            m4 = test_I4(L)
            out.append((k, i, last, m2, m3, m4))
            assert last > 0 and m2 > 0 and m3 > 0 and (m4 is None or m4 > 0)
    if verbose:
        print("k  i  (I1)        (I2)        (I3)          (I4)")
        for k, i, a, b, c, d in out:
            print(f"{k}  {i}  {str(a):<11} {str(b):<11} {str(c):<13} {'--' if d is None else d}")

    em = earlier_graph_margins()
    assert all(margin > 0 for margin in em)
    if verbose:
        print("earlier-graph minimum margins at 6,7,8,9:", [str(x) for x in em])
    return out, em


def earlier_graph_margins():
    res = []
    params = {
        6: (Fr(4, 3), 4, [(1, 1)]),
        7: (Fr(2), 5, [(1, 1)]),
        8: (Fr(7, 4), 5, [(1, 1)]),
        9: (Fr(12, 5), 6, [(1, 1), (1, 2), (2, 2)]),
    }
    for k, (d, ell, xy) in params.items():
        best = None
        for x, y in xy:
            N = ell + 1 - x
            W = d + 1 - x
            R = y - x
            A = (x - 1) * (d - 1 - Fr(x, 2))
            for v in range(3, N + 1):
                hv = max(1, v - N + 2)
                ev = min(binom2(v) - 1, binom2(v - hv) + hv * R)
                m = (v - 2) * W + A - ev
                best = m if best is None else min(best, m)
        res.append(best)
    return res


if __name__ == "__main__":
    run()
