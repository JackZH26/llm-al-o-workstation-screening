"""Orthographic, depth-buffered crystal drawings from the archived Cartesian sites.
No scientific positions are fitted or adjusted. Ball sizes are illustrative.
"""

import itertools
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from ase import Atoms
from ase.io import write
from matplotlib.colors import to_rgb
from PIL import Image
from scipy.spatial import ConvexHull, cKDTree

base = Path(__file__).resolve().parents[1]
data = base / "data"
fig = base / "figures"
struct = base / "structures"
for p in (fig, struct):
    p.mkdir(exist_ok=True)
cells = json.loads((data / "coordinates.json").read_text())
demo = json.loads((data / "example_cells.json").read_text())
colors = dict(
    Al="#4891db",
    O="#e54c40",
    B="#edaa46",
    C="#45596e",
    Li="#a795d5",
    Na="#7552bc",
    H="#e7edf5",
    Ni="#299971",
    F="#28b9cf",
    Sr="#dccd56",
    La="#d27fa3",
    Mg="#5db269",
)
radius = dict(
    Al=0.44,
    O=0.36,
    B=0.345,
    C=0.345,
    Li=0.36,
    Na=0.48,
    H=0.275,
    Ni=0.43,
    F=0.36,
    Sr=0.50,
    La=0.56,
    Mg=0.425,
)
edges = {
    tuple(sorted(q.split())): d
    for q, d in [
        ("Al O", 2.20),
        ("Al F", 2.15),
        ("Ni O", 2.52),
        ("Ni F", 2.52),
        ("B B", 1.86),
        ("B C", 1.86),
        ("Li H", 2.11),
    ]
}
ink = "#172f44"
muted = "#476174"


def unit(a):
    return np.asarray(a) / np.linalg.norm(a)


def dot(a, b):
    return np.einsum("...i,i->...", a, b)


sun = unit([-0.52, 0.82, 1.23])
shine = unit(sun + [0, 0, 1.0])


class View:
    def __init__(self, coords, scale):
        p = np.array(coords)
        self.corner = p[:, :2].min(0) - 0.71
        self.scale = scale
        self.width, self.height = np.ceil((np.ptp(p[:, :2], axis=0) + 1.42) * scale).astype(int)
        self.z = np.full((self.height, self.width), -100.0, dtype=float)
        self.rgb = np.ones((self.height, self.width, 3), np.float32)
        self.pz = self.z.copy()
        self.face = np.zeros_like(self.rgb)

    def cut(self, p, r):
        u = (np.asarray(p)[:, :2] - self.corner) * self.scale
        ll = np.maximum(0, np.floor(u.min(0) - r * self.scale - 1)).astype(int)
        hh = np.minimum(
            (self.width, self.height), np.ceil(u.max(0) + r * self.scale + 1)
        ).astype(int)
        i = np.s_[ll[1] : hh[1], ll[0] : hh[0]]
        y, x = np.mgrid[i]
        return i, self.corner[0] + x / self.scale, self.corner[1] + y / self.scale

    def shade(self, i, ok, d, n, c):
        m = ok & (d > self.z[i])
        if not np.any(m):
            return
        z = d[m]
        n = n[m]
        illumination = np.maximum(0, dot(n, sun))
        v = np.maximum(0, dot(n, shine))
        y = (
            np.array(to_rgb(c)) * (0.54 + 0.49 * illumination + 0.035 * n[:, 1])[:, None]
            + (0.18 * v**10 + 0.24 * v**50)[:, None]
        )
        y *= np.clip(0.73 + 0.32 * np.maximum(0, n[:, 2]), 0, 1)[:, None]
        fog = np.clip(0.126 - 0.036 * z, 0, 0.32)[:, None]
        self.rgb[i][m] = np.clip(y * (1 - fog) + fog, 0, 1)
        self.z[i][m] = z

    def ball(self, p, r, c):
        i, x, y = self.cut([p], r)
        x -= p[0]
        y -= p[1]
        z2 = r * r - x * x - y * y
        z = np.sqrt(np.maximum(z2, 0))
        self.shade(i, z2 >= 0, p[2] + z, np.stack((x, y, z), -1) / r, c)

    def rod(self, p, q, r, c):
        v = unit(q - p)
        i, x, y = self.cut([p, q], r)
        x -= p[0]
        y -= p[1]
        a = 1 - v[2] ** 2
        if a < 1.0e-8:
            return
        b = x * v[0] + y * v[1]
        disc = (v[2] * b) ** 2 - a * (x * x + y * y - b * b - r * r)
        z = (v[2] * b + np.sqrt(np.maximum(disc, 0))) / a
        t = b + z * v[2]
        n = (np.stack([x, y, z], -1) - t[..., None] * v) / r
        self.shade(i, (disc >= 0) & (t >= 0) & (t <= np.linalg.norm(q - p)), z + p[2], n, c)

    def poly(self, ns, c):
        hull = ConvexHull(ns)
        for (j, m, n), eq in zip(hull.simplices, hull.equations):
            p, q, r = ns[j], ns[m], ns[n]
            i, x, y = self.cut([p, q, r], 0.02)
            mat = np.array([q[:2] - p[:2], r[:2] - p[:2]]).T
            if abs(np.linalg.det(mat)) < 1e-6:
                continue
            u, v = np.linalg.inv(mat)
            a, b = u[0] * (x - p[0]) + u[1] * (y - p[1]), v[0] * (x - p[0]) + v[1] * (y - p[1])
            z = p[2] + a * (q[2] - p[2]) + b * (r[2] - p[2])
            sel = (a >= 0) & (b >= 0) & (a + b <= 1) & (z > self.pz[i])
            self.pz[i][sel] = z[sel]
            rgb = np.array(to_rgb(c)) * (0.68 + 0.29 * max(0, np.dot(eq[:3], sun)))
            self.face[i][sel] = rgb
            for a, b in ((p, q), (q, r), (p, r)):
                self.rod(a, b, 0.018, c)

    def raster(self):
        m = self.pz > self.z
        self.rgb[m] = 0.65 * self.rgb[m] + 0.35 * self.face[m]
        return Image.fromarray(np.rint(np.flipud(self.rgb) * 255).astype("uint8"))


def slab(key, scale=82):
    d = demo[key] if key in demo else cells[key]["static"]
    k = np.array(d["cell"])
    x = np.array(d["xyz"])
    sym = d["symbols"]
    # The primitive O3 cell has the layer normal along the sum of three basis vectors.
    if key == "NaMg":
        p = unit(k[0] - k[1])
        t = unit(k.sum(0))
        q = unit(np.cross(t, p))
        Q = np.array([p, q, t])
        k = k @ Q.T
        x = x @ Q.T
        k = np.array([k[0] - k[1], k[1] - k[2], k[0]])
    x -= x[sym.index("Al")].copy()
    x = (x @ np.linalg.inv(k) % 1) @ k
    phi, theta = np.radians((22, 10) if key in ("T670", "T674") else (14, 12))
    co, si = np.cos(phi), np.sin(phi)
    ct, st = np.cos(theta), np.sin(theta)
    R = np.array([[co, si, 0], [-si * st, co * st, ct], [si * ct, -co * ct, st]])
    nickel = key in ("T670", "T674")
    low, high = (-2.1, k[2, 2] - 1.40) if nickel else (-1.5, k[2, 2] - 1.65)
    if key in ("NaMg", "LiMg"):
        high = k[2, 2] - 1.6
    sym2 = []
    ps = []
    for f in itertools.product(range(-4, 5), range(-4, 5), range(-1, 2)):
        for a, y in zip(sym, x + np.asarray(f) @ k):
            if (
                low <= y[2] <= high
                and abs(y[0]) < (5.82 if nickel else 5.0)
                and abs(y[1]) < (4.0 if nickel else 3.56)
            ):
                sym2.append(a)
                ps.append(y @ R.T)
    ps = np.asarray(ps)
    assert set(sym2) == set(sym), key
    view = View(ps, scale)
    neighbors = {}
    for i, j in sorted(cKDTree(ps).query_pairs(2.54)):
        a, b = sym2[i], sym2[j]
        pair = tuple(sorted([a, b]))
        if np.linalg.norm(ps[i] - ps[j]) > edges.get(pair, 0):
            continue
        neighbors.setdefault(i, []).append(j)
        neighbors.setdefault(j, []).append(i)
        if "B" in pair:
            rad, col = 0.103, "#7e7569"
        elif "H" in pair:
            rad, col = 0.049, "#9189b2"
        else:
            rad, col = 0.069, "#8a9cab"
        view.rod(ps[i], ps[j], rad, col)
    for i, (p, a) in enumerate(zip(ps, sym2)):
        if a not in ("Ni", "Al") or i not in neighbors:
            continue
        env = ps[neighbors[i]]
        if len(env) in (4, 6) and np.linalg.matrix_rank(env - env[0], tol=0.01) == 3:
            view.poly(env, colors[a])
    for p, a in zip(ps, sym2):
        view.ball(p, radius[a], colors[a])
    return view.raster(), set(sym2)


def plate(out, items):
    plt.rcParams.update(
        {"font.family": "DejaVu Sans", "mathtext.fontset": "dejavusans", "pdf.fonttype": 42}
    )
    width = 7.04
    height = 4.22 if out == "families" else 3.71
    f = plt.figure(figsize=(width, height))
    el = set()
    for col, (key, label, ty) in enumerate(items):
        im, e = slab(key)
        el |= e
        w, h = im.size[0] / 82, im.size[1] / 82
        lim = min(2.24 / w, (height - 1.04) / h)
        mid = (0.5 + col) / 3
        y0 = (height - 0.58 + 0.44 - h * lim) / 2
        a = f.add_axes(
            [mid - w * lim / 2 / width, y0 / height, w * lim / width, h * lim / height]
        )
        a.imshow(im, interpolation="none")
        a.set_axis_off()
        f.text(
            col / 3 + 0.011,
            1 - 0.145 / height,
            "abc"[col],
            color=ink,
            weight="bold",
            fontsize=11,
            va="center",
        )
        f.text(
            mid + 0.009,
            1 - 0.15 / height,
            label,
            color=ink,
            fontsize=10.2,
            ha="center",
            va="center",
        )
        f.text(
            mid + 0.009,
            1 - 0.375 / height,
            ty,
            color=muted,
            fontsize=8.6,
            ha="center",
            va="center",
        )
        xbar = mid - 1.04 / width
        yy = 0.411 / height
        f.add_artist(
            plt.Line2D(
                [xbar, xbar + 2 * lim / width],
                [yy, yy],
                color=ink,
                lw=1.55,
                transform=f.transFigure,
            )
        )
        f.text(
            xbar + (2 * lim + 0.065) / width, yy, "2 Å", va="center", fontsize=7.3, color=muted
        )
    step = min(0.62, 6.8 / len(el))
    for i, a in enumerate([a for a in colors if a in el]):
        xd = 0.5 + (i - len(el) * 0.5 + 0.22) * step / width
        yd = 0.124 / height
        keyax = f.add_axes(
            [xd - 0.074 / width, yd - 0.074 / height, 0.148 / width, 0.148 / height]
        )
        v = View(np.zeros((1, 3)), 90)
        v.ball(np.zeros(3), 0.62, colors[a])
        keyax.imshow(v.raster(), interpolation="none")
        keyax.axis("off")
        f.text(xd + 0.09 / width, yd, a, fontsize=8.6, va="center", color=ink)
    for vx in (1 / 3, 2 / 3):
        f.add_artist(
            plt.Line2D(
                [vx, vx],
                [0.325 / height, 1 - 0.08 / height],
                color="#d5dfe4",
                lw=0.65,
                transform=f.transFigure,
            )
        )
    f.savefig(fig / (out + ".pdf"), metadata={"CreationDate": None, "Title": out})
    if out == "families":
        f.savefig(fig / "families-preview.png", dpi=230, facecolor="white")
    plt.close(f)


if __name__ == "__main__":
    for label, d in list(demo.items()) + [
        (key, a["static"]) for key, a in cells.items() if a.get("static")
    ]:
        atoms = Atoms(symbols=d["symbols"], positions=d["xyz"], cell=d["cell"], pbc=True)
        write(struct / (label + ".cif"), atoms, format="cif", wrap=True)
    plate(
        "families",
        [
            ("T723", r"NaLi$_2$AlO$_2$B$_3$C$_3$", "I   ·   T723"),
            ("T722", r"Li$_5$AlO$_2$B$_3$C$_3$H$_2$", "II   ·   T722"),
            ("T674", r"La$_2$SrAlNi$_2$O$_7$F$_2$", "III   ·   T674"),
        ],
    )
    plate(
        "benchmarks",
        [
            ("LiMg", r"LiMgAlO$_2$B$_2$", "S2   ·   DC-001"),
            ("NaMg", r"NaMgAlO$_2$B$_2$", "O3   ·   DC-002"),
            ("BC", r"Li$_3$Al$_2$O$_4$B$_2$C$_2$", "BC   ·   DC-003"),
        ],
    )
    print(len(list(struct.glob("*.cif"))), "coordinate exports. Two orthographic plates.")
