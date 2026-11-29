"""Synthetic unit tests of the archived HD95 implementation (measure.metrics) against variants and analytic values."""
import json, sys, numpy as np
from scipy.ndimage import binary_erosion, generate_binary_structure
from scipy.spatial import cKDTree
from skimage.measure import marching_cubes

def archived(t, p, ax):           # verbatim logic of Replay/outputs/physical_span/measure.py::metrics
    u, v = [np.argwhere(m & ~binary_erosion(m)) @ ax.T for m in (t, p)]
    return max(float(np.quantile(cKDTree(y).query(x)[0], .95)) for x, y in ((u, v), (v, u)))
def pooled(t, p, ax):
    u, v = [np.argwhere(m & ~binary_erosion(m)) @ ax.T for m in (t, p)]
    return float(np.quantile(np.concatenate([cKDTree(v).query(u)[0], cKDTree(u).query(v)[0]]), .95))
def conn26(t, p, ax):
    st = generate_binary_structure(3, 3)
    u, v = [np.argwhere(m & ~binary_erosion(m, st)) @ ax.T for m in (t, p)]
    return max(float(np.quantile(cKDTree(y).query(x)[0], .95)) for x, y in ((u, v), (v, u)))
def mesh(t, p, sp, k=6):
    def surf(m):
        v, f, _, _ = marching_cubes(np.pad(m, 1).astype(float), .5, spacing=sp); v = v - np.array(sp)
        tri = v[f]; area = .5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
        rng = np.random.default_rng(0); a = rng.random((len(f), k, 1)); b = rng.random((len(f), k, 1)); flip = (a + b) > 1
        a[flip], b[flip] = 1 - a[flip], 1 - b[flip]
        pts = tri[:, None, 0] + a * (tri[:, None, 1] - tri[:, None, 0]) + b * (tri[:, None, 2] - tri[:, None, 0])
        return pts.reshape(-1, 3), np.repeat(area / k, k)
    (pa, wa), (pb, wb) = surf(t), surf(p)
    def wq(d, w, q=.95):
        o = np.argsort(d); c = np.cumsum(w[o]) / w.sum(); return float(d[o][np.searchsorted(c, q)])
    return max(wq(cKDTree(pb).query(pa)[0], wa), wq(cKDTree(pa).query(pb)[0], wb))
def grid(shape, sp):
    z = [np.arange(n) * s for n, s in zip(shape, sp)]; return np.meshgrid(*z, indexing="ij")
def ball(X, c, r): return (X[0] - c[0]) ** 2 + (X[1] - c[1]) ** 2 + (X[2] - c[2]) ** 2 <= r ** 2
def analytic_shift(r, d, n=400000):  # P95 of distances from points on sphere A to sphere B shifted by d (both radius r)
    rng = np.random.default_rng(1); x = rng.normal(size=(n, 3)); x = r * x / np.linalg.norm(x, axis=1, keepdims=True)
    dist = np.abs(np.linalg.norm(x - np.array([d, 0, 0]), axis=1) - r); return float(np.quantile(dist, .95))
cases = []
for name, sp, shape in [("isotropic 1.5 mm", (1.5, 1.5, 1.5), (60, 60, 60)), ("anisotropic 0.8 x 0.8 x 5 mm", (0.8, 0.8, 5.0), (110, 110, 18)),
                        ("coarse in-plane 3.0 x 3.0 x 1.5 mm", (3.0, 3.0, 1.5), (30, 30, 60))]:
    X = grid(shape, sp); c = [s * n / 2 for s, n in zip(sp, shape)]; ax = np.diag(sp)
    tests = [("concentric spheres, r 20 vs 23 mm", ball(X, c, 20), ball(X, c, 23), 3.0),
             ("equal spheres shifted 4 mm", ball(X, c, 20), ball(X, [c[0] + 4, c[1], c[2]], 20), analytic_shift(20, 4)),
             ("identical sphere plus 6-mm island 45 mm away", ball(X, c, 20), ball(X, c, 20) | ball(X, [c[0], c[1], c[2] + 18 if sp[2] < 4 else c[2] + 30], 0) , None)]
    # island test: place island off-centre in-plane
    isl = ball(X, c, 20) | ball(X, [c[0] + 34 if shape[0] * sp[0] > 80 else c[0] + 30, c[1], c[2]], 6)
    tests[2] = ("identical sphere plus 6-mm-radius island", ball(X, c, 20), isl, None)
    for tname, t, p, truth in tests:
        row = dict(grid=name, case=tname, truth=truth, archived=archived(t, p, ax), pooled=pooled(t, p, ax), conn26=conn26(t, p, ax), mesh=mesh(t, p, sp))
        cases.append(row); print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in row.items()}, flush=True)
json.dump(cases, open(sys.argv[1], "w"), indent=1)
