"""Synthetic test models for GrooveFix.

Each model is an analytic signed distance function (negative inside) with a
narrow groove whose width varies along its length, plus metadata about the
groove (a sampled centre line with the true depth). ``dynamesh()`` imitates
ZBrush DynaMesh: voxelise at spacing h, blur a little, extract the surface.
Narrow parts of the groove fuse exactly the way DynaMesh fuses them.
"""
import numpy as np
from skimage import measure


# ----------------------------------------------------------------- SDF helpers
def capsule(P, a, b, r):
    a = np.asarray(a, float); b = np.asarray(b, float)
    pa = P - a
    ba = b - a
    h = np.clip((pa @ ba) / (ba @ ba), 0.0, 1.0)
    return np.linalg.norm(pa - h[:, None] * ba, axis=1) - r


def smin(a, b, k):
    if k <= 0:
        return np.minimum(a, b)
    h = np.clip(0.5 + 0.5 * (b - a) / k, 0.0, 1.0)
    return b * (1 - h) + a * h - k * h * (1 - h)


def smax(a, b, k):
    return -smin(-a, -b, k)


def smoothstep(e0, e1, x):
    t = np.clip((x - e0) / (e1 - e0), 0.0, 1.0)
    return t * t * (3 - 2 * t)


def sphere(P, c, r):
    return np.linalg.norm(P - np.asarray(c, float), axis=1) - r


# ----------------------------------------------------------------- models
class Model:
    name = "model"
    bbox = None          # (lo, hi)
    h_dyna = 0.4         # DynaMesh voxel size that damages the groove

    def sdf(self, P):
        raise NotImplementedError

    def groove_samples(self):
        """List of dicts: point on the groove bottom, opening direction, true depth, state."""
        raise NotImplementedError


class Knuckle(Model):
    """Bent finger (two capsules) with a flexion crease on the palm side.

    The crease is a V-shaped slit in the bisector plane of the joint. Its
    opening width is 0.10 over the middle 55 % of its length (DynaMesh fuses
    it: both walls stick together) and 1.0 near both ends (survives). On one
    side a short stretch is pinched shut at the surface but open underneath,
    which DynaMesh turns into a bridge over a tunnel.
    """
    name = "knuckle"

    def __init__(self, theta_deg=55.0, r=6.0, depth=2.4, amax_deg=70.0, h_dyna=0.42,
                 bridge=True, w_min=0.18):
        self.w_min = w_min
        self.r = r
        self.theta = np.radians(theta_deg)
        self.J = np.array([0.0, 0.0, 0.0])
        self.a1 = np.array([0.0, 0.0, 1.0])
        self.a2 = np.array([0.0, -np.sin(self.theta), np.cos(self.theta)])
        self.m = (self.a1 + self.a2) / np.linalg.norm(self.a1 + self.a2)
        palm = np.array([0.0, -1.0, 0.0])
        p = palm - (palm @ self.m) * self.m
        self.pdir = p / np.linalg.norm(p)
        self.qdir = np.cross(self.m, self.pdir)
        self.depth = depth
        self.amax = np.radians(amax_deg)
        self.h_dyna = h_dyna
        self.bridge = bridge
        self.bbox = (np.array([-7.5, -17.0, -9.0]), np.array([7.5, 7.5, 13.0]))

    def width(self, a, rho):
        """Opening width of the slit at angle a (radians) and in-plane radius rho."""
        t = np.abs(a) / self.amax
        w_open = self.w_min + (1.05 - self.w_min) * smoothstep(0.55, 0.78, t)
        # V profile: width shrinks linearly to 0 at the bottom of the slit
        bottom = self.r - self.depth_at(a)
        frac = np.clip((rho - bottom) / np.maximum(self.depth_at(a), 1e-6), 0.0, 1.0)
        w = w_open * frac ** 0.8
        if self.bridge:
            # pinch the top of the slit closed for 0.80 < a/amax < 0.88 (right side)
            ta = a / self.amax
            pinch = smoothstep(0.78, 0.81, ta) * (1 - smoothstep(0.87, 0.90, ta))
            top = smoothstep(self.r - 0.9, self.r - 0.5, rho)
            w = w * (1 - 0.92 * pinch * top)
        return w

    def depth_at(self, a):
        t = np.abs(a) / self.amax
        return self.depth * (1.0 - 0.25 * t * t)

    def finger(self, P):
        c1 = capsule(P, self.J - 22 * self.a1, self.J, self.r)
        c2 = capsule(P, self.J, self.J + 20 * self.a2, self.r * 0.96)
        return smin(c1, c2, 1.2)

    def slit(self, P):
        d = P - self.J
        x = d @ self.pdir
        y = d @ self.qdir
        zp = d @ self.m
        rho = np.sqrt(x * x + y * y)
        a = np.arctan2(y, x)
        w = self.width(a, rho)
        bottom = self.r - self.depth_at(a)
        s_plane = np.abs(zp) - 0.5 * w
        s_bottom = bottom - rho
        s_ang = (np.abs(a) - self.amax) * rho
        return np.maximum(np.maximum(s_plane, s_bottom), s_ang)

    def sdf(self, P):
        return smax(self.finger(P), -self.slit(P), 0.12)

    def groove_samples(self, n=161):
        out = []
        for a in np.linspace(-self.amax * 0.97, self.amax * 0.97, n):
            dirv = np.cos(a) * self.pdir + np.sin(a) * self.qdir
            D = self.depth_at(a)
            bottom = self.J + (self.r - D) * dirv
            t = abs(a) / self.amax
            ta = a / self.amax
            if t < 0.62:
                state = "fused"
            elif self.bridge and 0.79 < ta < 0.89:
                state = "bridge"
            elif t < 0.75:
                state = "partial"
            else:
                state = "open"
            along = -np.sin(a) * self.pdir + np.cos(a) * self.qdir
            out.append(dict(p=bottom, up=dirv, depth=D, s=a * self.r, state=state,
                            plane_n=self.m, along=along, across=self.m,
                            width=float(self.width(np.array([a]), np.array([self.r]))[0])))
        return out


class ClothFold(Model):
    """Thick wavy cloth panel with a deep narrow fold (a V slit along a curve).

    The fold is narrow (fused by DynaMesh) for |x| < 5 and open elsewhere.
    Four small bumps sit on ONE wall of the open part: DynaMesh keeps them as
    lumps sticking into the groove (the single-side case).
    """
    name = "cloth"

    def __init__(self, h_dyna=0.42, depth=3.2, bumps=True, w_min=0.18):
        self.w_min = w_min
        self.h_dyna = h_dyna
        self.depth = depth
        self.bumps = bumps
        self.bbox = (np.array([-21.0, -11.0, -8.5]), np.array([21.0, 11.0, 4.5]))
        self.bump_x = [-16.0, -11.5, 9.5, 14.5] if bumps else []

    def top(self, x, y):
        return 0.9 * np.sin(x / 7.0) + 0.6 * np.cos(y / 6.0)

    def path(self, x):
        return 3.0 * np.sin(x / 9.0)

    def path_d(self, x):
        return 3.0 / 9.0 * np.cos(x / 9.0)

    def width(self, x, frac):
        w_open = self.w_min + (0.95 - self.w_min) * smoothstep(5.0, 8.0, np.abs(x))
        return w_open * np.clip(frac, 0, 1) ** 0.7

    def panel(self, P):
        x, y, z = P[:, 0], P[:, 1], P[:, 2]
        t = self.top(x, y)
        d_top = z - t
        d_bot = (t - 7.0) - z
        d_xy = np.maximum(np.abs(x) - 21.0, np.abs(y) - 11.0)
        # a soft ridge along the fold so the walls stand up a little
        yy = y - self.path(x)
        ridge = 1.3 * np.exp(-(yy / 3.2) ** 2) * (1 - smoothstep(15, 20, np.abs(x)))
        d_top = z - (t + ridge)
        return np.maximum(np.maximum(d_top, d_bot), d_xy) * 0.9

    def slit(self, P):
        x, y, z = P[:, 0], P[:, 1], P[:, 2]
        yy = (y - self.path(x)) / np.sqrt(1 + self.path_d(x) ** 2)
        surf = self.top(x, y) + 1.3 * np.exp(-((y - self.path(x)) / 3.2) ** 2)
        bottom = surf - self.depth
        frac = (z - bottom) / self.depth
        w = self.width(x, frac)
        s_plane = np.abs(yy) - 0.5 * w
        s_bottom = bottom - z
        s_x = np.abs(x) - 17.0
        return np.maximum(np.maximum(s_plane, s_bottom), s_x)

    def sdf(self, P):
        d = smax(self.panel(P), -self.slit(P), 0.12)
        if self.bumps:
            for xb in self.bump_x:
                yb = self.path(xb)
                surf = self.top(xb, yb) + 1.3
                zb = surf - self.depth * 0.3
                half = 0.5 * float(self.width(np.array([xb]), np.array([0.7]))[0])
                nrm = np.array([-self.path_d(xb), 1.0, 0.0])
                nrm /= np.linalg.norm(nrm)
                # sits ON the -y wall: sticks ~0.4 into the gap, one side only
                c = np.array([xb, yb, zb]) - nrm * half
                d = smin(d, sphere(P, c, 0.42), 0.06)
        return d

    def groove_samples(self, n=161):
        out = []
        for x in np.linspace(-16.8, 16.8, n):
            y = self.path(x)
            surf = self.top(x, y) + 1.3
            bottom = np.array([x, y, surf - self.depth])
            tx = np.array([1.0, self.path_d(x), 0.0])
            tx /= np.linalg.norm(tx)
            state = "fused" if abs(x) < 5.6 else ("partial" if abs(x) < 7.5 else "open")
            if self.bumps and min(abs(x - b) for b in self.bump_x) < 0.6:
                state = "bump"
            acr = np.array([-self.path_d(x), 1.0, 0.0])
            acr /= np.linalg.norm(acr)
            out.append(dict(p=bottom, up=np.array([0, 0, 1.0]), depth=self.depth, s=x,
                            state=state, plane_n=tx, along=tx, across=acr,
                            width=float(self.width(np.array([x]), np.array([1.0]))[0])))
        return out


class HairParting(Model):
    """Two hair clumps on a scalp patch with a parting groove between them."""
    name = "hair"

    def __init__(self, h_dyna=0.42):
        self.h_dyna = h_dyna
        self.bbox = (np.array([-22.0, -12.0, -6.0]), np.array([22.0, 12.0, 9.0]))

    def gap(self, x):
        return 0.05 + 0.7 * smoothstep(4.0, 7.0, np.abs(x))

    def sdf(self, P):
        x, y, z = P[:, 0], P[:, 1], P[:, 2]
        scalp = np.maximum(z - 0.02 * (x * x + y * y) * 0.0 - 0.0, -z - 5.0)
        scalp = np.maximum(scalp, np.maximum(np.abs(x) - 20, np.abs(y) - 10))
        g = self.gap(x)
        # clumps: flattened tubes along x, lying on the scalp
        ry, rz = 3.2, 2.2
        yc = 3.2 + 0.5 * g
        d1 = np.sqrt(((y - yc) / ry) ** 2 + ((z - 1.2) / rz) ** 2) - 1.0
        d2 = np.sqrt(((y + yc) / ry) ** 2 + ((z - 1.2) / rz) ** 2) - 1.0
        d1 = d1 * min(ry, rz)
        d2 = d2 * min(ry, rz)
        ends = np.abs(x) - 18.0
        d1 = np.maximum(d1, ends)
        d2 = np.maximum(d2, ends)
        return smin(smin(scalp, d1, 0.6), d2, 0.6)

    def groove_samples(self, n=121):
        out = []
        for x in np.linspace(-16, 16, n):
            state = "fused" if abs(x) < 4.6 else ("partial" if abs(x) < 6.5 else "open")
            out.append(dict(p=np.array([x, 0.0, 0.6]), up=np.array([0, 0, 1.0]), depth=2.6, s=x,
                            state=state, plane_n=np.array([1.0, 0, 0]), along=np.array([1.0, 0, 0]),
                            across=np.array([0, 1.0, 0]), width=float(self.gap(np.array([x]))[0])))
        return out


# ----------------------------------------------------------------- meshing
def sample_grid(f, lo, hi, h, chunk=2_000_000):
    lo = np.asarray(lo, float); hi = np.asarray(hi, float)
    n = np.ceil((hi - lo) / h).astype(int) + 1
    xs = [lo[i] + h * np.arange(n[i]) for i in range(3)]
    vals = np.empty(int(np.prod(n)), dtype=np.float32)
    X, Y = np.meshgrid(xs[0], xs[1], indexing="ij")
    XY = np.stack([X.ravel(), Y.ravel()], axis=1)
    per = len(XY)
    k = 0
    for iz, zv in enumerate(xs[2]):
        P = np.concatenate([XY, np.full((per, 1), zv)], axis=1)
        vals[iz * per:(iz + 1) * per] = f(P)
        k += per
    vals = vals.reshape(n[2], n[0], n[1]).transpose(1, 2, 0)  # (nx, ny, nz)
    return vals, lo, n


def mesh_level(vals, lo, h, level=0.0, invert=False):
    v = -vals if invert else vals
    lvl = -level if invert else level
    # pad so the surface closes
    pad = np.pad(v, 1, mode="constant", constant_values=float(v.max()) if not invert else float(v.max()))
    verts, faces, _, _ = measure.marching_cubes(pad, level=lvl, spacing=(h, h, h),
                                                allow_degenerate=False, method="lewiner")
    verts = verts - h + np.asarray(lo)
    V, F = clean_mesh(verts, faces)
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    if np.einsum("ij,ij->i", a, np.cross(b, c)).sum() < 0:
        F = F[:, ::-1].copy()
    return V, F


def clean_mesh(V, F):
    # merge duplicate vertices, drop degenerate faces, keep largest components only if tiny noise
    key = np.round(V / 1e-9).astype(np.int64)
    _, inv, = np.unique(key, axis=0, return_inverse=True)[0:2]
    uniq, first = np.unique(inv, return_index=True)
    V2 = V[first]
    remap = np.empty(inv.max() + 1, np.int64)
    remap[uniq] = np.arange(len(uniq))
    F2 = remap[inv[F]]
    good = (F2[:, 0] != F2[:, 1]) & (F2[:, 1] != F2[:, 2]) & (F2[:, 0] != F2[:, 2])
    return V2, F2[good]


def ground_truth(model, h=0.1):
    vals, lo, n = sample_grid(model.sdf, model.bbox[0], model.bbox[1], h)
    return mesh_level(vals, lo, h, 0.0)


def dynamesh(model, h=None, fine=3, blur=0.45, seed=0):
    """Imitate DynaMesh at voxel size h.

    The signed distance is sampled on a grid three times finer than h, clipped,
    blurred with a Gaussian of sigma = blur * h and re-sampled at spacing h for
    the iso-surface. A slit narrower than about 0.7 h has its whole tent-shaped
    distance profile pushed below zero by the blur, so its walls fuse -- the way
    DynaMesh fuses narrow grooves -- while wider gaps survive with a rounded,
    partly filled bottom. Convex and concave corners round off at scale ~h.
    """
    from scipy import ndimage
    h = h or model.h_dyna
    hf = h / fine
    rng = np.random.default_rng(seed)
    off = rng.uniform(0, h, 3)
    lo = model.bbox[0] - 3 * h + off
    hi = model.bbox[1] + 3 * h
    vals, lo, n = sample_grid(model.sdf, lo, hi, hf)
    np.clip(vals, -2.5 * h, 2.5 * h, out=vals)
    vals = ndimage.gaussian_filter(vals, blur * h / hf, mode="nearest")
    coarse = vals[::fine, ::fine, ::fine]
    return mesh_level(coarse, lo, h, 0.0)


def write_obj_mask(path, V, F, mask=None):
    """Plain OBJ with an optional ZBrush #MRGB block carrying the mask (1 = masked)."""
    import sys, os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "engine"))
    import objio
    mrgb = None
    if mask is not None:
        base = np.full(len(V), b"ffffffff", dtype="S8")
        mrgb = objio.mrgb_with_mask(base, mask)
    counts = np.full(len(F), F.shape[1], np.int64)
    objio.write_obj(path, V, (counts, F.ravel()), np.zeros(len(F), np.int64), [b"Group1"], mrgb,
                    [b"# test model"])


def groove_mask(V, model, states=("fused", "partial", "bridge", "bump"), radius=1.6, extend=1.5,
                which=None):
    """Mask (0/1) of vertices near the damaged stretch of the groove centre line.

    radius: distance from the groove's vertical centre segment; extend: extra arc
    length beyond the damaged stretch at both ends.
    """
    from scipy.spatial import cKDTree
    gs = model.groove_samples()
    s = np.array([g["s"] for g in gs])
    bad = np.array([g["state"] in states for g in gs])
    if which is not None:
        bad &= which(s)
    if not bad.any():
        return np.zeros(len(V))
    s0, s1 = s[bad].min() - extend, s[bad].max() + extend
    pts = []
    for g in gs:
        if s0 <= g["s"] <= s1:
            for t in np.linspace(-0.2, 1.4, 12):
                pts.append(g["p"] + g["up"] * g["depth"] * t)
    tree = cKDTree(np.asarray(pts))
    d, _ = tree.query(V)
    return (d < radius).astype(float)
