"""Turn analysed grooves into a carve volume, subtract it, rebuild the OBJ."""
import numpy as np
import manifold3d as m3
from scipy.spatial import cKDTree
from skimage import measure

import meshutil
import objio
from sdf import LocalSDF
from groove import GOOD, FILLED, BRIDGE, BUMP, Flag


# ------------------------------------------------------------------ groove volume
def _lerp_rows(arr, k0, f):
    return arr[k0] * (1 - f)[:, None] + arr[k0 + 1] * f[:, None] if arr.ndim == 2 else arr[k0] * (1 - f) + arr[k0 + 1] * f


def groove_field(seg, X, eps, k_range):
    """Implicit of the carve volume: negative inside. X (n,3)."""
    ka, kb = k_range
    s = seg.s
    tree = cKDTree(seg.P[ka:kb + 1])
    _, kn = tree.query(X)
    kn = kn + ka
    a = ((X - seg.P[kn]) * seg.T[kn]).sum(1)
    sf = s[kn] + a
    ks = np.arange(len(s), dtype=float)
    kf = np.interp(sf, s, ks)
    k0 = np.clip(np.floor(kf).astype(np.int64), 0, len(s) - 2)
    f = np.clip(kf - k0, 0.0, 1.0)
    P = _lerp_rows(seg.P, k0, f)
    B = _lerp_rows(seg.B, k0, f)
    N = _lerp_rows(seg.N, k0, f)
    B /= np.linalg.norm(B, axis=1)[:, None]
    N /= np.linalg.norm(N, axis=1)[:, None]
    d = X - P
    u = (d * B).sum(1)
    z = (d * N).sum(1)
    lid = _lerp_rows(seg.lid, k0, f)
    Deff = _lerp_rows(seg.Deff, k0, f)
    J = len(seg.eta)
    eta = (lid - z) / Deff
    ej = np.clip(eta, 0.0, 1.0) * (J - 1)
    j0 = np.clip(np.floor(ej).astype(np.int64), 0, J - 2)
    fj = ej - j0

    def bil(A):
        a00 = A[k0, j0]; a01 = A[k0, j0 + 1]; a10 = A[k0 + 1, j0]; a11 = A[k0 + 1, j0 + 1]
        return (a00 * (1 - f) * (1 - fj) + a01 * (1 - f) * fj + a10 * f * (1 - fj) + a11 * f * fj)

    # inset from the walls: generous where the groove is intact (never graze it),
    # small where the walls themselves are being re-cut
    wd = _lerp_rows(seg.wdm, k0, f)
    # the same inset everywhere: a wall that is cut almost parallel to itself leaves
    # wafer-thin wedges; staying a little inside the gap avoids grazing cuts
    eps_f = np.full_like(wd, eps)
    uL = bil(seg.uL) + eps_f
    uR = bil(seg.uR) - eps_f
    hup = max(1.5 * seg.h, 0.25 * seg.open_w)
    psi = np.maximum(uL - u, u - uR)
    psi = np.maximum(psi, z - (lid + hup))
    # rounded bottom: half disc under the last level
    uL1 = seg.uL[k0, -1] * (1 - f) + seg.uL[k0 + 1, -1] * f + eps_f
    uR1 = seg.uR[k0, -1] * (1 - f) + seg.uR[k0 + 1, -1] * f - eps_f
    c1 = 0.5 * (uL1 + uR1)
    r1 = np.maximum(0.5 * (uR1 - uL1), 0.0)
    zb = lid - Deff
    # the references end in a thin crack of length `tip` below the w_thr level: the
    # carve continues as a slit of the minimum width to that depth, with a round end
    tip = getattr(seg, "tip", 0.0) * np.clip(wd * 1.5, 0.0, 1.0)
    zend = zb - np.maximum(tip - r1, 0.0)
    below = z < zend
    slot = np.abs(u - c1) - r1
    cap = np.where(below, np.sqrt((u - c1) ** 2 + (z - zend) ** 2) - r1, slot)
    psi = np.where(eta > 1.0, np.maximum(psi, cap), psi)
    psi = np.maximum(psi, s[ka] - sf)
    psi = np.maximum(psi, sf - s[kb])
    dact = np.interp(sf, s, np.minimum(seg.d_act, 1e6))
    psi = np.maximum(psi, dact)
    return psi


def carve_range(seg):
    """Station range the carve volume spans: carved stations plus ~2h of references."""
    dmg = np.isfinite(seg.d_act) & (seg.d_act < 0)
    if not dmg.any():
        return None
    idx = np.flatnonzero(dmg)
    pad = max(2, int(round(2.0 * seg.h / seg.ds)))
    return max(0, idx[0] - pad), min(len(seg.s) - 1, idx[-1] + pad)


def build_volume(seg, V, F, prot_tri, eps_h=0.10, step_h=0.15, log=print):
    """Mesh of the carve volume for one segment (closed, outward), or None.

    Also returns flags where the mask boundary stopped the carve.
    """
    kr = carve_range(seg)
    if kr is None:
        return None, []
    ka, kb = kr
    h = seg.h
    eps = eps_h * h
    hup = max(1.5 * h, 0.25 * seg.open_w)
    # bounding box from the station polygons
    pts = []
    for k in range(ka, kb + 1):
        for z in (seg.lid[k] + hup, seg.lid[k] - seg.Deff[k] - getattr(seg, "tip", 0.0)):
            for u in (np.nanmin(seg.uL[k]) - eps, np.nanmax(seg.uR[k]) + eps):
                pts.append(seg.P[k] + u * seg.B[k] + z * seg.N[k])
    pts = np.asarray(pts)
    step = step_h * h
    lo = pts.min(0) - 3 * step
    hi = pts.max(0) + 3 * step
    n = np.ceil((hi - lo) / step).astype(int) + 1
    if np.prod(n) > 40_000_000:
        step = ((np.prod(hi - lo)) / 40_000_000) ** (1 / 3)
        n = np.ceil((hi - lo) / step).astype(int) + 1
    xs = [lo[i] + step * np.arange(n[i]) for i in range(3)]
    X = np.stack(np.meshgrid(*xs, indexing="ij"), -1).reshape(-1, 3)
    psi = groove_field(seg, X, eps, (ka, kb))
    # keep away from protected faces (outside the mask nothing may change)
    near = psi < 2 * step
    flags = []
    if prot_tri.any():
        loc = LocalSDF(V, F, lo, hi, 2 * h, keep_faces=prot_tri)
        if not loc.empty:
            dprot = np.full(len(X), np.inf)
            dprot[near] = loc.unsigned(X[near])
            eps_p = 0.12 * h
            clipped = (psi < -0.5 * step) & (dprot < eps_p)
            psi = np.maximum(psi, eps_p - dprot)
            if clipped.sum() * step ** 3 > (0.8 * h) ** 3:
                c = X[clipped]
                # one flag per cluster
                tree = cKDTree(c)
                used = np.zeros(len(c), bool)
                for i in range(len(c)):
                    if used[i]:
                        continue
                    nb = tree.query_ball_point(c[i], 3 * h)
                    used[nb] = True
                    flags.append(Flag(c[nb].mean(0), "MASKEDGE",
                                      "遮罩没盖住这里，沟只修到遮罩边上",
                                      "The mask stops here; the groove was repaired up to the mask edge"))
                    if len(flags) >= 6:
                        break
    grid = psi.reshape(n)
    if (grid < 0).sum() == 0:
        return None, flags
    pad = np.pad(grid, 1, mode="constant", constant_values=float(np.max(grid)) + step)
    verts, faces, _, _ = measure.marching_cubes(pad, level=0.0, spacing=(step, step, step),
                                                allow_degenerate=False)
    verts = verts - step + lo
    verts = taubin(verts, faces, iterations=6)
    # orientation: outward normals for the negative inside
    faces = np.ascontiguousarray(faces[:, ::-1])
    vol = _signed_volume(verts, faces)
    if vol < 0:
        faces = faces[:, ::-1].copy()
    try:
        K = m3.Manifold(m3.Mesh64(vert_properties=np.ascontiguousarray(verts, dtype=np.float64),
                                  tri_verts=np.ascontiguousarray(faces, dtype=np.uint64)))
    except Exception as exc:  # pragma: no cover
        log("carve volume rejected: %s" % exc)
        K = None
    if K is None or K.status() != m3.Error.NoError or K.is_empty():
        log("carve volume not manifold (%s); using level_set" % (K.status() if K is not None else "?"))
        from scipy.interpolate import RegularGridInterpolator
        rgi = RegularGridInterpolator(xs, grid, bounds_error=False, fill_value=float(np.max(grid)))

        def fsdf(x, y, z):
            return -float(rgi((x, y, z)))
        K = m3.Manifold.level_set(fsdf, list(lo) + list(hi), step, 0.0)
        if K.is_empty():
            return None, flags
    parts = K.decompose()
    if len(parts) > 1:
        parts.sort(key=lambda p: -p.volume())
        keep = [p for p in parts if p.volume() > 0.02 * parts[0].volume()]
        K = m3.Manifold.batch_boolean(keep, m3.OpType.Add) if len(keep) > 1 else keep[0]
    return K, flags


def taubin(V, F, iterations=6, lam=0.5, mu=-0.53):
    """Taubin smoothing (no shrinkage) with uniform weights."""
    from scipy import sparse
    n = len(V)
    e = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    A = sparse.coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)).tocsr()
    A = ((A + A.T) > 0).astype(float)
    deg = np.asarray(A.sum(1)).ravel()
    deg[deg == 0] = 1
    X = V.copy()
    for _ in range(iterations):
        for w in (lam, mu):
            L = (A @ X) / deg[:, None] - X
            X = X + w * L
    return X


def _signed_volume(V, F):
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


# ------------------------------------------------------------------ boolean + rebuild
class CarveResult:
    pass


def carve_mesh(obj, F, tri_face, volumes, changed_mask_value=0.3, log=print, flip_new=False):
    """Subtract the volumes from the mesh and rebuild polygons, groups and #MRGB.

    obj: ObjMesh, F/tri_face: its triangulation. Returns CarveResult.
    """
    V = obj.V
    ntri = len(F)
    M = m3.Manifold(m3.Mesh64(vert_properties=np.ascontiguousarray(V), tri_verts=np.ascontiguousarray(F, dtype=np.uint64),
                              face_id=np.arange(ntri, dtype=np.uint64)))
    if M.status() != m3.Error.NoError:
        raise RuntimeError("NOTMANIFOLD:%s" % M.status())
    off = ntri
    Ks = []
    for K in volumes:
        km = K.to_mesh64()
        kt = np.asarray(km.tri_verts)
        kv = np.asarray(km.vert_properties)[:, :3]
        Ks.append(m3.Manifold(m3.Mesh64(vert_properties=np.array(kv, dtype=np.float64, order="C"), tri_verts=np.array(kt, dtype=np.uint64, order="C"),
                                        face_id=np.arange(off, off + len(kt), dtype=np.uint64))))
        off += len(kt)
    Kall = Ks[0] if len(Ks) == 1 else m3.Manifold.batch_boolean(Ks, m3.OpType.Add)
    R = M - Kall
    out = R.to_mesh64()
    RV = np.asarray(out.vert_properties)[:, :3].astype(np.float64)
    RT = np.asarray(out.tri_verts).astype(np.int64)
    RF = np.asarray(out.face_id).astype(np.int64)
    res = CarveResult()
    res.removed_volume = float(M.volume() - R.volume())
    RV, RT, RF, res.collapsed = _collapse_slivers(V, RV, RT, RF, ntri)
    # ---- map result vertices to original vertices (exact positions)
    nv = len(V)
    key_o = np.ascontiguousarray(V).view(np.dtype((np.void, 24))).ravel()
    key_r = np.ascontiguousarray(RV).view(np.dtype((np.void, 24))).ravel()
    order = np.argsort(key_o)
    ks = key_o[order]
    pos = np.searchsorted(ks, key_r)
    pos = np.clip(pos, 0, len(ks) - 1)
    hit = ks[pos] == key_r
    r2o = np.where(hit, order[pos], -1)
    # ---- which polygons survive untouched
    from_m = RF < ntri
    tri_ok = np.zeros(len(RT), bool)
    if from_m.any():
        idxs = np.flatnonzero(from_m)
        ot = F[RF[idxs]]
        mt = r2o[RT[idxs]]
        same = np.zeros(len(idxs), bool)
        for rot in range(3):
            same |= np.all(np.roll(mt, rot, axis=1) == ot, axis=1)
        tri_ok[idxs] = same
    npoly = obj.n_faces
    poly_of = np.full(len(RT), -1, np.int64)
    poly_of[from_m] = tri_face[RF[from_m]]
    need = obj.counts - 2
    got_ok = np.bincount(poly_of[tri_ok], minlength=npoly)
    got_all = np.bincount(poly_of[from_m], minlength=npoly)
    unchanged = (got_ok == need) & (got_all == need)
    # polygons with no triangle left were removed entirely
    res.polys_removed = int(((got_all == 0)).sum())
    res.polys_modified = int((~unchanged & (got_all > 0)).sum())
    # ---- new / dead vertices
    used_r = np.zeros(len(RV), bool)
    used_r[RT.ravel()] = True
    orig_used = np.zeros(nv, bool)
    orig_used[r2o[used_r & (r2o >= 0)]] = True
    new_r = np.flatnonzero(used_r & (r2o < 0))
    dead = np.flatnonzero(~orig_used)
    res.n_new_vertices = len(new_r)
    res.n_dead_vertices = len(dead)
    if len(new_r) == 0 and len(dead) == 0 and unchanged.all():
        res.changed = False
        return res
    res.changed = True
    final_of_orig = np.arange(nv)
    final_of_orig[~orig_used] = -1
    final_of_new = np.empty(len(new_r), np.int64)
    moved = np.zeros(nv, bool)
    k = min(len(new_r), len(dead))
    final_of_new[:k] = dead[:k]
    if len(new_r) > len(dead):
        final_of_new[k:] = nv + np.arange(len(new_r) - k)
        n_final = nv + len(new_r) - len(dead)
    else:
        # fill the remaining holes with vertices from the end of the list
        holes = list(dead[k:])
        n_final = nv - len(holes)
        tail = [i for i in range(nv - 1, -1, -1) if orig_used[i] and i >= n_final]
        for hole, src in zip(sorted(h for h in holes if h < n_final), tail):
            final_of_orig[src] = hole
            moved[src] = True
    r2f = np.full(len(RV), -1, np.int64)
    r2f[r2o >= 0] = final_of_orig[r2o[r2o >= 0]]
    r2f[new_r] = final_of_new
    # final positions
    Vf = np.empty((n_final, 3))
    keep_o = np.flatnonzero(orig_used)
    Vf[final_of_orig[keep_o]] = V[keep_o]
    Vf[final_of_new] = RV[new_r]
    vert_src = np.full(n_final, -1, np.int64)
    vert_src[final_of_orig[keep_o]] = keep_o
    # ---- polygons
    polys_counts = []
    polys_idx = []
    poly_src = []
    poly_grp = []
    keep_p = np.flatnonzero(unchanged)
    for p in keep_p.tolist():
        vv = obj.idx[obj.offsets[p]:obj.offsets[p + 1]]
        polys_counts.append(len(vv))
        polys_idx.append(final_of_orig[vv])
        poly_src.append(p if not moved[vv].any() else -1)
        poly_grp.append(obj.face_group[p])
    new_tris = np.flatnonzero(~(from_m & unchanged[np.maximum(poly_of, 0)]))
    # groups for new triangles: owning polygon, or nearest modified polygon for carve faces
    mod_polys = np.flatnonzero(~unchanged)
    grp_new = np.full(len(new_tris), -1, np.int64)
    own = poly_of[new_tris]
    has_own = own >= 0
    grp_new[has_own] = obj.face_group[own[has_own]]
    if (~has_own).any():
        ref_polys = mod_polys if len(mod_polys) else np.arange(npoly)
        cen = np.array([V[obj.idx[obj.offsets[p]:obj.offsets[p + 1]]].mean(0) for p in ref_polys[:200000]])
        tc = RV[RT[new_tris[~has_own]]].mean(1)
        _, nn = cKDTree(cen).query(tc)
        grp_new[~has_own] = obj.face_group[ref_polys[nn]]
    tri_final = r2f[RT[new_tris]]
    if flip_new:
        tri_final = tri_final[:, ::-1].copy()
    counts = np.array(polys_counts + [3] * len(new_tris), np.int64)
    idx = np.concatenate(polys_idx + [tri_final.ravel()]) if (polys_idx or len(tri_final)) else np.zeros(0, np.int64)
    psrc = np.array(poly_src + [-1] * len(new_tris), np.int64)
    pgrp = np.array(poly_grp + grp_new.tolist(), np.int64)
    # ---- ZBrush updates positions only when the vertex count is unchanged:
    # make sure the count differs by splitting one new edge
    if n_final == nv:
        Vf, counts, idx, psrc, pgrp, vert_src = _split_one(Vf, counts, idx, psrc, pgrp, vert_src,
                                                          len(polys_counts))
        n_final += 1
    # ---- per-vertex values
    changed_v = np.zeros(n_final, bool)
    changed_v[tri_final.ravel()] = True
    if len(vert_src) > nv:
        pass
    res.V = Vf
    res.counts = counts
    res.idx = idx
    res.poly_src = psrc
    res.poly_group = pgrp
    res.vert_src = vert_src
    res.changed_v = changed_v
    res.new_tri_count = len(new_tris)
    res.n_final = n_final
    res.kept_polys = len(keep_p)
    return res


def _collapse_slivers(V0, RV, RT, RF, ntri, rel=1e-3, max_edge=0.05):
    """Clean up near-zero-area triangles made by the boolean.

    Needles (one very short edge): the short edge is collapsed, only when it has at
    least one new vertex (into the original vertex when there is one, else into the
    midpoint) and the link condition holds. Caps (no short edge, one vertex almost
    on the opposite edge): that longest edge is flipped, only between triangles that
    are not untouched originals. The mesh stays a closed 2-manifold and original
    vertices never move.
    """
    if len(RT) == 0:
        return RV, RT, RF, 0
    key0 = np.ascontiguousarray(V0).view(np.dtype((np.void, 24))).ravel()
    keyr = np.ascontiguousarray(RV).view(np.dtype((np.void, 24))).ravel()
    is_orig = np.isin(keyr, key0)
    scale = float(np.median(np.linalg.norm(RV[RT[:, 1]] - RV[RT[:, 0]], axis=1))) or 1.0
    RV = RV.copy()
    RT = RT.copy()
    alive = np.ones(len(RT), bool)
    done = 0
    for _ in range(8):
        P = RV[RT]
        e = np.stack([np.linalg.norm(P[:, 1] - P[:, 0], axis=1), np.linalg.norm(P[:, 2] - P[:, 1], axis=1),
                      np.linalg.norm(P[:, 0] - P[:, 2], axis=1)], 1)
        area = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
        longest = e.max(1)
        height = 2 * area / np.maximum(longest, 1e-300)
        bad = np.flatnonzero(alive & (height < rel * scale))
        if len(bad) == 0:
            break
        # vertex -> faces
        order = np.argsort(RT.ravel(), kind="stable")
        vf_v = RT.ravel()[order]
        vf_f = order // 3
        starts = np.searchsorted(vf_v, np.arange(len(RV)))
        ends = np.searchsorted(vf_v, np.arange(len(RV)), side="right")

        def faces_of(v):
            fs = vf_f[starts[v]:ends[v]]
            return fs[alive[fs]]
        progress = False
        touched = set()
        dirty = set()       # vertices whose faces changed in this pass: adjacency is stale
        for t in bad.tolist():
            if not alive[t] or t in touched:
                continue
            tri = RT[t]
            if dirty.intersection(tri.tolist()):
                continue
            collapsed = False
            # candidate edges, shortest first
            cand = sorted(((e[t, i], tri[i], tri[(i + 1) % 3]) for i in range(3)))
            for el, a, b in cand:
                if is_orig[a] and is_orig[b]:
                    continue
                if el > max_edge * scale:
                    break
                fa = faces_of(a)
                fb = faces_of(b)
                if dirty.intersection(RT[fa].ravel().tolist()) or dirty.intersection(RT[fb].ravel().tolist()):
                    continue
                shared = np.intersect1d(fa, fb)
                if len(shared) != 2:
                    continue
                na = set(RT[fa].ravel().tolist()) - {a}
                nb = set(RT[fb].ravel().tolist()) - {b}
                opp = set(RT[shared].ravel().tolist()) - {a, b}
                if (na & nb) != opp:
                    continue
                # merge into an endpoint (the original one if any): no vertex moves
                keep, drop = (a, b) if (is_orig[a] or not is_orig[b]) else (b, a)
                for f in fb.tolist() if drop == b else fa.tolist():
                    RT[f][RT[f] == drop] = keep
                alive[shared] = False
                touched.update(np.concatenate([fa, fb]).tolist())
                dirty.update(RT[fa].ravel().tolist())
                dirty.update(RT[fb].ravel().tolist())
                done += 1
                progress = True
                collapsed = True
                break
            if collapsed:
                continue
            # cap: flip the longest edge (a, b) to (c, d)
            i = int(np.argmax(e[t]))
            a, b, c = tri[i], tri[(i + 1) % 3], tri[(i + 2) % 3]
            shared = np.intersect1d(faces_of(a), faces_of(b))
            if len(shared) != 2:
                continue
            t2 = int(shared[shared != t][0])
            if t2 in touched:
                continue
            tri2 = RT[t2].tolist()
            if dirty.intersection(tri2):
                continue
            if is_orig[tri2].all() or is_orig[tri].all():
                continue
            k2 = tri2.index(b)
            if tri2[(k2 + 1) % 3] != a:
                continue
            d = tri2[(k2 + 2) % 3]
            if d == c or np.intersect1d(faces_of(c), faces_of(d)).size:
                continue
            n_old = (np.cross(RV[b] - RV[a], RV[c] - RV[a]) + np.cross(RV[a] - RV[b], RV[d] - RV[b]))
            T1 = [a, d, c]
            T2 = [d, b, c]
            n1 = np.cross(RV[T1[1]] - RV[T1[0]], RV[T1[2]] - RV[T1[0]])
            n2 = np.cross(RV[T2[1]] - RV[T2[0]], RV[T2[2]] - RV[T2[0]])
            if n1 @ n_old <= 0 or n2 @ n_old <= 0:
                continue
            h_new = min(np.linalg.norm(n1) / max(np.linalg.norm(RV[d] - RV[a]), np.linalg.norm(RV[c] - RV[d]),
                                                np.linalg.norm(RV[a] - RV[c]), 1e-300),
                        np.linalg.norm(n2) / max(np.linalg.norm(RV[b] - RV[d]), np.linalg.norm(RV[c] - RV[b]),
                                                np.linalg.norm(RV[d] - RV[c]), 1e-300))
            if h_new <= height[t]:
                continue
            RT[t] = T1
            RT[t2] = T2
            touched.update([t, t2])
            dirty.update([a, b, c, d])
            done += 1
            progress = True
        if not progress:
            break
    return RV, RT[alive], RF[alive], done


def _split_one(Vf, counts, idx, psrc, pgrp, vert_src, first_new):
    """Split the longest edge shared by two triangles among the new ones (adds one vertex)."""
    offs = np.zeros(len(counts) + 1, np.int64)
    np.cumsum(counts, out=offs[1:])
    tri_ids = np.flatnonzero((counts == 3) & (np.arange(len(counts)) >= first_new))
    T = np.stack([idx[offs[t]:offs[t] + 3] for t in tri_ids]) if len(tri_ids) else np.zeros((0, 3), np.int64)
    best = None
    edge_map = {}
    for ti, tri in zip(tri_ids.tolist(), T.tolist()):
        for a, b in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            edge_map.setdefault((min(a, b), max(a, b)), []).append(ti)
    for (a, b), ts in edge_map.items():
        if len(ts) == 2:
            L = np.linalg.norm(Vf[a] - Vf[b])
            if best is None or L > best[0]:
                best = (L, a, b, ts)
    if best is None:
        return Vf, counts, idx, psrc, pgrp, vert_src
    _, a, b, ts = best
    m = len(Vf)
    Vf = np.vstack([Vf, 0.5 * (Vf[a] + Vf[b])])
    vert_src = np.append(vert_src, -1)
    idx = idx.copy()
    extra_c, extra_i, extra_s, extra_g = [], [], [], []
    for t in ts:
        tri = idx[offs[t]:offs[t] + 3].tolist()
        # rotate so that (a,b) or (b,a) is the first edge
        for r in range(3):
            x, y, z = tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]
            if {x, y} == {a, b}:
                break
        idx[offs[t]:offs[t] + 3] = [x, m, z]
        extra_c.append(3)
        extra_i.extend([m, y, z])
        extra_s.append(-1)
        extra_g.append(pgrp[t])
    counts = np.concatenate([counts, extra_c])
    idx = np.concatenate([idx, extra_i])
    psrc = np.concatenate([psrc, extra_s])
    pgrp = np.concatenate([pgrp, extra_g])
    return Vf, counts, idx, psrc, pgrp, vert_src
