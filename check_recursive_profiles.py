import sys
from fractions import Fraction as Fr
from profiles import Level, pos, binom2, row_params
from check_profile_certificate import test_I1, test_I3, test_I4


def test_I2_fast(L):
    best = None
    for a in range(0, L.T + 1):
        if a == 1:
            continue
        ya = L.y(a)
        S = L.P(a)
        for t in range(a, L.T + 1):
            if t > a:
                S += pos(ya - (t - 1) - 2)
            if t == 0:
                continue
            m = (L.n - t - 3) * L.dat(a, t) - L.B(L.i - t) - S
            if best is None or m < best:
                best = m
    return best


def sizes(smax):
    ks = []
    for k in range(10, 3 * smax + 4):
        q, row, s, ell, beta = row_params(k)
        if q >= 3 and s <= smax:
            ks.append(k)
    return ks


def run(smax=47, verbose=True):
    ok = True
    nlev = 0
    worst = [None] * 4
    for k in sizes(smax):
        s = Level(k, 2).s
        mins = [None] * 4
        for i in range(2, s + 1):
            L = Level(k, i)
            nlev += 1
            vals = [test_I1(L), test_I2_fast(L), test_I3(L), test_I4(L)]
            for idx, v in enumerate(vals):
                if v is None:
                    continue
                if v <= 0:
                    ok = False
                    print("FAIL", k, i, idx + 1, v)
                mins[idx] = v if mins[idx] is None else min(mins[idx], v)
                worst[idx] = v if worst[idx] is None else min(worst[idx], v)
        if verbose:
            print(k, s, " ".join("--" if m is None else f"{float(m):.4f}" for m in mins), flush=True)
    print(f"sizes: {len(sizes(smax))}, levels: {nlev}, overall minima:",
          " ".join("--" if m is None else f"{float(m):.4f}" for m in worst))
    print("all margins strictly positive:", ok)
    return ok


if __name__ == "__main__":
    raise SystemExit(0 if run(int(sys.argv[1]) if len(sys.argv) > 1 else 47) else 1)
