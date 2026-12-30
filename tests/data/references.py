# The references in this folder, made apart from the crate, with NumPy and pwlf for Python.
#
#   python references.py grid        grid.json        every combination of grid positions
#   python references.py exact       exact.json       the true optimum, breakpoints anywhere
#   python references.py exact_more  exact_more.json  the same, other seeds and shapes
#   python references.py pwlf        pwlf.json        pwlf, the best of five seeds
#   python references.py pwlf_more   pwlf_more.json   the same, other seeds and shapes
#   python references.py pwlf_big    pwlf_big.json    the same, 60 to 250 points
#   python references.py breaks      breaks.json      least squares with breakpoints given
#
# With --points after the name, only the points are written, without the reference: to check
# that the data come out the same without running pwlf, which takes long.
#
# Made with Python 3.13, NumPy 2.6, SciPy 1.18 and pwlf 2.7.0. The `_more` sets were made
# after the defaults of the crate were chosen, to check them.
import itertools, json, math, sys
import numpy as np

# --- Least squares with the breakpoints given -------------------------------------------

def hat(x, y, breaks):
    """The heights at `breaks` that fit best, by numpy.linalg.lstsq on the hat basis, and the
    sum of squared residuals. The end lines go on past the first and last breakpoints."""
    breaks = np.asarray(breaks, dtype=float)
    k = len(breaks) - 1
    X = np.zeros((len(x), k + 1))
    j = np.clip(np.searchsorted(breaks, x, side='left') - 1, 0, k - 1)
    t = (x - breaks[j]) / (breaks[j + 1] - breaks[j])
    X[np.arange(len(x)), j] += 1 - t
    X[np.arange(len(x)), j + 1] += t
    h, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ h
    return h, float(r @ r)

def lines_ok(u, breaks, ends_open=False):
    """Whether each line has two distinct x at least, counting its ends."""
    k = len(breaks) - 1
    for j in range(k):
        lo = -np.inf if ends_open and j == 0 else breaks[j]
        hi = np.inf if ends_open and j + 1 == k else breaks[j + 1]
        if breaks[j] >= breaks[j + 1] or np.count_nonzero((u >= lo) & (u <= hi)) < 2:
            return False
    return True

def sst(y):
    return float(((y - y.mean()) ** 2).sum())

# --- grid.json: every combination of positions --------------------------------------------

def positions(u, between):
    """Each distinct x and `between` evenly spaced positions in each gap."""
    p = []
    for i in range(len(u) - 1):
        for r in range(between + 1):
            p.append(u[i] + (u[i + 1] - u[i]) * r / (between + 1))
    p.append(u[-1])
    return p

def grid(points_only):
    def shape(rng, x):
        kind = int(rng.integers(0, 4))
        if kind == 0:
            return np.sin(x)
        if kind == 1:
            return np.abs(x - 4) + 0.5 * np.maximum(x - 7, 0)
        if kind == 2:
            return np.where(x < 5, 0.0, x - 5)
        return 0.3 * x
    cases = []
    rng = np.random.default_rng(20261229)
    while len(cases) < 60:
        n = int(rng.integers(4, 19))
        k = int(rng.integers(1, 5))
        between = int(rng.integers(0, 4)) if k <= 3 else int(rng.integers(0, 2))
        step = [0.1, 0.5, 1.0][int(rng.integers(0, 3))]
        x = np.round(rng.uniform(0, 10, n) / step) * step
        y = shape(rng, x) + rng.normal(0, float(rng.choice([0.0, 0.05, 0.3])), n)
        x = x + (1.7e9 if len(cases) % 10 == 9 else 0.0)   # times in seconds
        u = np.unique(x)
        if len(u) < k + 1:
            continue
        p = positions(u, between)
        if math.comb(len(p) - 2, k - 1) > 60000:
            continue
        best = (math.inf, None)
        for inner in itertools.combinations(range(1, len(p) - 1), k - 1):
            br = [p[0]] + [p[i] for i in inner] + [p[-1]]
            if lines_ok(u, br):
                ssr = hat(x, y, br)[1]
                if ssr < best[0]:
                    best = (ssr, br)
        cases.append({'x': x.tolist(), 'y': y.tolist(), 'segments': k, 'between': between,
                      'ssr': best[0], 'breaks': [float(v) for v in best[1]], 'sst': sst(y)})
    return 'brute force over every combination of positions, numpy.linalg.lstsq ' + np.__version__, cases

# --- exact.json: the optimum with breakpoints anywhere ------------------------------------
#
# Hudson (1966): at the optimum, each breakpoint is either at a distinct x, where the lines
# meet, or inside a gap between two distinct x, where the lines at its sides are the best
# that need not meet and cross inside that gap. The least error of all such structures
# that are feasible is the optimum.

def structure_fit(x, y, nodes):
    """Least squares for a structure: ('d', v) the lines meet at the distinct x v; ('g', i)
    they are fitted apart on each side of the gap between u[i] and u[i + 1]. The error and
    each line as (start, height, end, height), or None if a line is not determined."""
    u = np.unique(x)
    k = len(nodes) - 1
    pos = lambda n: n[1] if n[0] == 'd' else (u[n[1]] + u[n[1] + 1]) / 2
    idx, p = [], 1
    start = 0
    for j in range(k):
        end = p
        p += 1
        idx.append((start, end))
        if j + 1 < k:
            if nodes[j + 1][0] == 'd':
                start = end
            else:
                start = p
                p += 1
    X = np.zeros((len(x), p))
    for j in range(k):
        ta, tb = pos(nodes[j]), pos(nodes[j + 1])
        own = np.where((x >= ta if j == 0 else x > ta) & (x <= tb))[0]
        if np.count_nonzero((u >= ta) & (u <= tb)) < 2:
            return None
        for i in own:
            t = (x[i] - ta) / (tb - ta)
            X[i, idx[j][0]] += 1 - t
            X[i, idx[j][1]] += t
    if np.linalg.matrix_rank(X) < p:
        return None
    h, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ h
    lines = [(pos(nodes[j]), h[idx[j][0]], pos(nodes[j + 1]), h[idx[j][1]]) for j in range(k)]
    return float(r @ r), lines

def crossings(nodes, lines, u):
    """The breakpoints of a structure: where the lines cross in each gap, or None if they do
    not cross inside it."""
    breaks = [nodes[0][1]]
    for j in range(1, len(nodes) - 1):
        n = nodes[j]
        if n[0] == 'd':
            breaks.append(n[1])
            continue
        (a0, ha0, b0, hb0), (a1, ha1, b1, hb1) = lines[j - 1], lines[j]
        s0, s1 = (hb0 - ha0) / (b0 - a0), (hb1 - ha1) / (b1 - a1)
        if s0 == s1:
            return None
        v = (ha1 - ha0 + s0 * a0 - s1 * a1) / (s0 - s1)
        if not (u[n[1]] < v < u[n[1] + 1]):
            return None
        breaks.append(v)
    breaks.append(nodes[-1][1])
    return breaks

def optimum(x, y, k):
    u = np.unique(x)
    inner = [('d', v) for v in u[1:-1]] + [('g', i) for i in range(len(u) - 1)]
    inner.sort(key=lambda n: n[1] if n[0] == 'd' else (u[n[1]] + u[n[1] + 1]) / 2)
    best = None
    for combo in itertools.combinations(inner, k - 1):
        nodes = [('d', u[0])] + list(combo) + [('d', u[-1])]
        r = structure_fit(x, y, nodes)
        if r is None:
            continue
        b = crossings(nodes, r[1], u)
        if b is not None and (best is None or r[0] < best[0]):
            best = (r[0], b)
    return best

OPTIMUM = 'least of the feasible structures (Hudson 1966), each solved by numpy.linalg.lstsq'

def exact(points_only):
    rng = np.random.default_rng(20261231)
    cases = []
    while len(cases) < 60:
        n = int(rng.integers(8, 15))
        k = int(rng.integers(2, 5))
        x = np.sort(rng.uniform(0, 10, n))
        if len(cases) % 10 == 9:
            x = np.round(x * 2) / 2                       # repeated x
        y = first_shapes(rng, x, n)
        if len(np.unique(x)) < 2 * k:
            continue
        b = optimum(x, y, k)
        if b is None:
            continue
        cases.append({'x': x.tolist(), 'y': y.tolist(), 'segments': k, 'exact': b[0],
                      'breaks': [float(v) for v in b[1]]})
    return OPTIMUM, cases

def first_shapes(rng, x, n):
    """The shapes the defaults were chosen on."""
    kind = int(rng.integers(0, 3))
    if kind == 0:
        y = np.sin(x)
    elif kind == 1:
        y = np.abs(x - 3) - 0.7 * np.maximum(x - 6.5, 0)
    else:
        y = np.cumsum(rng.normal(0, 1, n))
    return y + rng.normal(0, float(rng.choice([0.02, 0.1, 0.4])), n)

def other_shapes(rng, x):
    """Other shapes, to check the defaults."""
    kind = int(rng.integers(0, 5))
    if kind == 0:
        # a piecewise linear curve with three random breakpoints
        b = np.sort(rng.uniform(x.min(), x.max(), 3))
        s = rng.normal(0, 1.5, 4)
        y = s[0] * x + sum((s[i + 1] - s[i]) * np.maximum(x - b[i], 0) for i in range(3))
    elif kind == 1:
        y = np.exp(x / 4)
    elif kind == 2:
        y = np.where(x > np.median(x), 2.0, 0.0)          # a step
    elif kind == 3:
        y = np.log1p(x - x.min()) * np.cos(x / 2)
    else:
        y = np.cumsum(rng.normal(0, 1, len(x)))
        y[rng.integers(0, len(x))] += 8.0                  # an outlier
    return y + rng.normal(0, float(rng.choice([0.01, 0.1, 0.5])), len(x))

# --- pwlf -----------------------------------------------------------------------------------

def pwlf_runs(x, y, k, points_only):
    """The error of pwlf with seeds 0 to 4."""
    if points_only:
        return []
    import pwlf
    runs = []
    for seed in range(5):
        model = pwlf.PiecewiseLinFit(x, y, seed=seed)
        model.fit(k)
        runs.append(float(model.ssr))
    return runs

PWLF = 'pwlf 2.7.0, fit(k), seeds 0 to 4'

def pwlf_first(points_only):
    rng = np.random.default_rng(20261230)
    cases = []
    while len(cases) < 60:
        n = int(rng.integers(12, 41))
        k = int(rng.integers(2, 6))
        x = np.sort(rng.uniform(0, 10, n))
        y = first_shapes(rng, x, n)
        if len(np.unique(x)) < k + 1:
            continue
        cases.append({'x': x.tolist(), 'y': y.tolist(), 'segments': k,
                      'pwlf': pwlf_runs(x, y, k, points_only)})
    return PWLF, cases

def pwlf_big(points_only):
    rng = np.random.default_rng(20270101)
    cases = []
    while len(cases) < 20:
        n = int(rng.integers(60, 251))
        k = int(rng.integers(3, 7))
        x = np.sort(rng.uniform(0, 10, n))
        y = first_shapes(rng, x, n)
        cases.append({'x': x.tolist(), 'y': y.tolist(), 'segments': k,
                      'pwlf': pwlf_runs(x, y, k, points_only)})
    return PWLF, cases

def more(which, points_only):
    rng = np.random.default_rng(20270102 if which == 'exact' else 20270103)
    cases = []
    while len(cases) < (40 if which == 'exact' else 30):
        if which == 'exact':
            n, k = int(rng.integers(8, 14)), int(rng.integers(2, 5))
        else:
            n, k = int(rng.integers(15, 81)), int(rng.integers(2, 7))
        x = np.sort(rng.uniform(-5, 20, n))
        if len(cases) % 7 == 6:
            x = np.round(x)                               # repeated x
        y = other_shapes(rng, x)
        if len(np.unique(x)) < 2 * k:
            continue
        case = {'x': x.tolist(), 'y': y.tolist(), 'segments': k}
        if which == 'exact':
            b = optimum(x, y, k)
            if b is None:
                continue
            case['exact'] = b[0]
            case['breaks'] = [float(v) for v in b[1]]
        else:
            case['pwlf'] = pwlf_runs(x, y, k, points_only)
        cases.append(case)
    return (OPTIMUM if which == 'exact' else PWLF), cases

# --- breaks.json ----------------------------------------------------------------------------

def breaks(points_only):
    rng = np.random.default_rng(20270104)
    cases = []
    while len(cases) < 40:
        n = int(rng.integers(5, 200))
        k = int(rng.integers(1, 7))
        x = rng.uniform(0, 10, n)
        if len(cases) % 5 == 1:
            x = np.round(x * 2) / 2                       # repeated x
        if len(cases) % 5 == 2:
            x = x * 86400 + 1.7e9                         # dates, in seconds
        lo, hi = x.min(), x.max()
        inner = np.sort(rng.uniform(lo, hi, k - 1))
        ends = [lo, hi]
        if len(cases) % 4 == 3:
            w = hi - lo
            ends = [lo + 0.1 * w, hi - 0.1 * w]          # points past the ends
        br = np.concatenate([[ends[0]], inner, [ends[1]]])
        if not lines_ok(np.unique(x), br, ends_open=True):
            continue
        y = (np.sin(x / (x.max() - x.min() + 1e-300) * 6) * 3 + rng.normal(0, 0.2, n)
             + 1000.0 * (len(cases) % 3 == 0))
        h, ssr = hat(x, y, br)
        cases.append({'x': x.tolist(), 'y': y.tolist(), 'breaks': br.tolist(),
                      'heights': h.tolist(), 'ssr': ssr, 'sst': sst(y)})
    return 'numpy.linalg.lstsq ' + np.__version__ + ' on the hat basis', cases

if __name__ == '__main__':
    name = sys.argv[1]
    points_only = '--points' in sys.argv[2:]
    make = {
        'grid': grid, 'exact': exact, 'pwlf': pwlf_first, 'pwlf_big': pwlf_big, 'breaks': breaks,
        'exact_more': lambda p: more('exact', p), 'pwlf_more': lambda p: more('pwlf', p),
    }[name]
    source, cases = make(points_only)
    with open(name + '.json', 'w') as f:
        json.dump({'source': source, 'cases': cases}, f)
