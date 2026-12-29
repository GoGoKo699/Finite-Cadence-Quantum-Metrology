"""Deterministic finite tests of the one-message argument. Uses only Python 3."""
import cmath
import json
import math
from fractions import Fraction as Q


# tau = 1, gamma = 1/2. Frequencies and phases are in single-cell units.
W = Q(1, 64)
EPS = Q(1, 8)         # target radius EPS / ell
DELTA = 1 / 128       # test perturbation of either quadrature


def require(test, reason):
    if not test:
        raise AssertionError(reason)


def f(z):
    """Corrected 01 coherence from the exact telegraph solution (U6)."""
    k = math.sqrt(0.25 - z*z)
    return math.exp(-0.5) * (math.cosh(k) + (0.5 - 1j*z)*math.sinh(k)/k)


def phase(z):
    return -cmath.phase(f(z))


def net_size(width, ell):
    """Exact ceiling of width * sqrt(ell), for a positive rational width."""
    q = width**2 * ell
    return 1 + math.isqrt((q.numerator - 1) // q.denominator)


def step(interval, center, omega, ell, signs, corrupt):
    # Every midpoint is probed. Only the index used for analysis is selected.
    lo, hi = interval
    m = net_size(hi - lo, ell)
    index = min(m - 1, max(0, int((center - lo)*m/(hi - lo))))
    field = float(lo + (hi - lo)*Q(2*index + 1, 2*m))
    z = omega - field
    xy = f(z).conjugate() ** ell
    if corrupt:
        xy = -xy
    else:
        xy += DELTA * signs
        xy = complex(max(-1., min(1., xy.real)), max(-1., min(1., xy.imag)))
    measured = cmath.phase(xy)
    predicted = ell * phase(center - field)
    turns = round((predicted - measured) / math.tau)
    lifted = measured + turns * math.tau

    # Project the estimate onto the allowed movement interval, even on failure.
    radius = float(3*EPS/ell)
    left, right = max(float(lo), center - radius), min(float(hi), center + radius)
    for _ in range(42):
        mid = (left + right) / 2
        if ell * phase(mid - field) < lifted:
            left = mid
        else:
            right = mid
    return (left + right) / 2, abs(f(z)) ** ell, turns


def check_unwrapping():
    L = 2**16
    levels = [1 << s for s in range(L.bit_length())]
    intervals = [(-W, W), (-W, -W/3), (-W/7, 2*W/7), (3*W/4, W)]
    paths = wraps = 0
    min_visibility = 1.
    worst = 0.
    for lo, hi in intervals:
        for j in range(9):
            omega = float(lo + (hi - lo)*j/8)
            for signs in (1+1j, -1+1j, 1-1j, -1-1j):
                # The bad path reverses the quadratures at every remaining step.
                for first_bad in levels + [None]:
                    paths += 1
                    center = float((lo + hi)/2)
                    for ell in levels:
                        corrupt = first_bad is not None and ell >= first_bad
                        center, visibility, turns = step(
                            (lo, hi), center, omega, ell, signs, corrupt)
                        if not corrupt:
                            wraps += int(turns != 0)
                            min_visibility = min(min_visibility, visibility)
                            require(visibility >= math.exp(-9/16)-1e-10, "visibility")
                            require(ell*abs(center-omega) <= EPS + 1e-9, "phase lift")
                    if first_bad is not None:
                        worst = max(worst, first_bad * abs(center-omega))
    require(wraps > 0, "winding numbers never exercised")
    require(0.25 < worst <= 8*EPS + 1e-9, "first-failure displacement")
    return dict(paths=paths, nonzero_lifts=wraps, minimum_good_visibility=min_visibility,
                max_error_times_first_bad_length=worst)


def scan_cost(L, width, pilot_reps=None):
    # Include every field, repeated independent preparations and both quadratures.
    cells, tail = 0, Q()
    for stage in range(L.bit_length()):
        ell = 1 << stage
        k = L.bit_length() - stage
        reps = pilot_reps or math.ceil(2*math.log(4*8**k) / DELTA**2)
        cells += 2*ell*net_size(width, ell)*reps
        if pilot_reps is None:
            require(math.log(4) - reps*DELTA**2/2 <= -k*math.log(8) + 1e-12,
                    "quadrature tail")
            tail += Q((L//ell)**2, 8**k)
    require(tail <= Q(1, 4), "first-failure risk sum")
    return cells


def check_budget():
    # Large symbolic cell counts keep even loose concentration constants visible.
    rows = []
    for n in (96, 120, 144):
        N = 1 << n
        root = math.isqrt(N)
        stages = root.bit_length()
        reps = math.ceil(2*math.log(4*stages*N**3) / DELTA**2)
        require(math.log(4*stages) - reps*DELTA**2/2 <= -3*math.log(N)+1e-12,
                "pilot failure")
        pilot = scan_cost(root, 2*W, reps)
        for K in (1, 7, root//32, root, 2*root):
            used = min(K, root)
            width = min(2*W, 2*W/used + 2*EPS/root)
            for i in {0, used//2, used-1}:
                a, b = -W + 2*W*i/used, -W + 2*W*(i+1)/used
                lo, hi = max(-W, a-EPS/root), min(W, b+EPS/root)
                require(hi-lo <= width and lo <= a < b <= hi, "padded subband")
            # Largest dyadic <= min(N, (N K)^(2/3)), with a fixed safety factor.
            exponent = min(n, (((N*K)**2).bit_length() - 1)//3)
            L = 1 << (exponent - 24)
            require((L << 24)**3 <= min(N**3, (N*K)**2) < (L << 25)**3,
                    "dyadic terminal length")
            total = pilot + scan_cost(L, width)
            require(total <= N, "unpaid sensing cells")
            rows.append(total/N)
    return dict(budgets=len(rows), max_charged_fraction=max(rows))


def check_split():
    """Integrate near counts and far inverse squares on rational intervals."""
    N, K = 2**24, 8
    w = Q(1, 512)
    require(w**3 * N*K == 1, "window scaling")
    left, right = -W/2, W/2
    # Run lengths encode a pilot and K suffixes. Resonant windows overlap.
    # Some fields lie outside the comparison interval.
    pilot = [(W, N//8)]
    suffixes = [[(-W/2 + (2*j+1)*W/(2*K), 3*N//4), (-W, N//8)]
                for j in range(K)]
    slots = pilot + [pair for suffix in suffixes for pair in suffix]
    require(sum(m for _, m in slots) <= K*N, "pilot duplication")
    edges = sorted({left, right} | {c+d for c, _ in slots for d in (-w, w)
                                     if left < c+d < right})
    near = far = union_near = Q()
    for a, b in zip(edges, edges[1:]):
        def integrals(schedule):
            count, info = Q(), Q()
            for c, m in schedule:
                if abs((a+b)/2 - c) <= w:
                    count += (b-a)*m
                else:
                    require(min(abs(a-c), abs(b-c)) >= w, "rank singularity")
                    info += m*(1/(a-c) - 1/(b-c))
            return count, info

        counts = [integrals(pilot + suffix)[0] for suffix in suffixes]
        n_all, i_all = integrals(slots)
        near += max(counts)
        union_near += n_all
        far += i_all
    require(2*w*N < near <= union_near <= 2*w*N*K, "branch union")
    require(0 < far <= 2*N*K/w, "integrated far cost")
    return dict(N=N, K=K, near_over_single_schedule_bound=float(near/(2*w*N)),
                far_over_union_bound=float(far*w/(2*N*K)))


if __name__ == "__main__":
    print(json.dumps(dict(scan=check_unwrapping(), charging=check_budget(),
                          split=check_split()), indent=2))
