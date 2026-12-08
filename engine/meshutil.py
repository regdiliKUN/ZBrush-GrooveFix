"""Mesh helpers: normals, adjacency, graph distances, checks."""
import numpy as np
from scipy import sparse
from scipy.sparse import csgraph


def face_normals(V, F, unit=True):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    if unit:
        ln = np.linalg.norm(n, axis=1)
        n = n / np.maximum(ln, 1e-300)[:, None]
    return n


def vertex_normals(V, F):
    fn = face_normals(V, F, unit=False)  # area weighted
    vn = np.zeros_like(V)
    for k in range(3):
        np.add.at(vn, F[:, k], fn)
    ln = np.linalg.norm(vn, axis=1)
    return vn / np.maximum(ln, 1e-300)[:, None]


def vertex_areas(V, F):
    a = 0.5 * np.linalg.norm(np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]]), axis=1)
    va = np.zeros(len(V))
    for k in range(3):
        np.add.at(va, F[:, k], a / 3.0)
    return va


def unique_edges(F):
    e = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    e.sort(axis=1)
    return np.unique(e, axis=0)


def poly_edges(counts, offsets, idx):
    """Undirected edges of polygons (sorted pairs, unique)."""
    nxt = np.arange(len(idx)) + 1
    ends = offsets[1:] - 1
    nxt[ends] = offsets[:-1]
    e = np.stack([idx, idx[nxt]], axis=1)
    e.sort(axis=1)
    return np.unique(e, axis=0)


def adjacency(n, E, w=None):
    if w is None:
        w = np.ones(len(E))
    A = sparse.coo_matrix((np.r_[w, w], (np.r_[E[:, 0], E[:, 1]], np.r_[E[:, 1], E[:, 0]])), shape=(n, n))
    return A.tocsr()


def graph_distances(V, E, sources, limit=np.inf, subset=None):
    """Dijkstra distances (edge lengths) from a set of source vertices.

    subset: boolean vertex mask restricting the graph (None = whole mesh).
    Returns distances for all vertices (inf where unreachable).
    """
    if subset is not None:
        keep = subset[E[:, 0]] & subset[E[:, 1]]
        E = E[keep]
    w = np.linalg.norm(V[E[:, 0]] - V[E[:, 1]], axis=1)
    w = np.maximum(w, 1e-12)
    A = adjacency(len(V), E, w)
    d = csgraph.dijkstra(A, directed=False, indices=np.atleast_1d(sources), limit=limit, min_only=True)
    return d


def components(n, E, subset):
    keep = subset[E[:, 0]] & subset[E[:, 1]]
    A = adjacency(n, E[keep])
    ncomp, lab = csgraph.connected_components(A, directed=False)
    lab = lab.copy()
    lab[~subset] = -1
    # relabel to 0..k-1 by size (largest first)
    ids, counts = np.unique(lab[lab >= 0], return_counts=True)
    order = ids[np.argsort(-counts)]
    remap = -np.ones(ncomp, np.int64)
    remap[order] = np.arange(len(order))
    out = np.where(lab >= 0, remap[np.maximum(lab, 0)], -1)
    return out, len(order)


def edge_check(F):
    """(n_boundary_edges, n_nonmanifold_edges, n_orientation_conflicts) for a triangle mesh."""
    he = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    key = np.sort(he, axis=1)
    _, inv, cnt = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    boundary = int((cnt == 1).sum())
    nonman = int((cnt > 2).sum())
    # orientation: for edges with 2 uses, the directed halfedges must be opposite
    _, dcnt = np.unique(he, axis=0, return_counts=True)
    conflicts = int((dcnt > 1).sum())
    return boundary, nonman, conflicts


def tri_tri_intersections(V, F, cand_a, cand_b, eps=1e-9, strict=True):
    """Vectorised triangle pair intersection test (non-coplanar, shared vertices excluded).

    cand_a, cand_b: arrays of triangle indices forming candidate pairs.
    Returns a boolean array: True where the pair intersects.
    """
    A = F[cand_a]
    B = F[cand_b]
    share = (A[:, :, None] == B[:, None, :]).any(axis=(1, 2))
    res = np.zeros(len(cand_a), bool)
    idx = np.flatnonzero(~share)
    if len(idx) == 0:
        return res
    A = A[idx]; B = B[idx]
    hit = np.zeros(len(idx), bool)
    for (P, Q) in ((A, B), (B, A)):
        t0, t1, t2 = V[Q[:, 0]], V[Q[:, 1]], V[Q[:, 2]]
        for (i, j) in ((0, 1), (1, 2), (2, 0)):
            p0 = V[P[:, i]]
            p1 = V[P[:, j]]
            hit |= _seg_tri(p0, p1, t0, t1, t2, eps, strict)
    res[idx] = hit
    return res


def _seg_tri(p0, p1, a, b, c, eps, strict=True):
    """Segment p0-p1 crosses triangle abc. strict: the crossing point must lie inside
    the triangle and inside the segment (touching along edges does not count)."""
    d = p1 - p0
    e1 = b - a
    e2 = c - a
    h = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(det) > eps * (np.linalg.norm(e1, axis=1) * np.linalg.norm(e2, axis=1) * np.linalg.norm(d, axis=1) + 1e-300)
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    s = p0 - a
    u = inv * np.einsum("ij,ij->i", s, h)
    q = np.cross(s, e1)
    v = inv * np.einsum("ij,ij->i", d, q)
    t = inv * np.einsum("ij,ij->i", e2, q)
    tol = 1e-6 if strict else -1e-7
    return ok & (u > tol) & (v > tol) & (u + v < 1 - tol) & (t > tol) & (t < 1 - tol)


def self_intersections(V, F, faces=None, others=None, strict=True):
    """Pairs of intersecting triangles among `faces` and between `faces` and `others`.

    Broad phase: bounding boxes on a uniform grid sized by the typical triangle.
    Returns an (k,2) array of triangle index pairs.
    """
    if faces is None:
        faces = np.arange(len(F))
    faces = np.asarray(faces)
    pool = faces if others is None else np.unique(np.concatenate([faces, others]))
    if len(pool) == 0:
        return np.zeros((0, 2), np.int64)
    T = V[F[pool]]
    lo = T.min(axis=1)
    hi = T.max(axis=1)
    size = np.median(hi - lo) * 2.0 + 1e-12
    org = lo.min(axis=0)
    glo = np.floor((lo - org) / size).astype(np.int64)
    ghi = np.floor((hi - org) / size).astype(np.int64)
    span = ghi - glo + 1
    # each triangle goes into every cell it overlaps (usually 1-8)
    cells = []
    owners = []
    for dx in range(int(span[:, 0].max())):
        for dy in range(int(span[:, 1].max())):
            for dz in range(int(span[:, 2].max())):
                m = (dx < span[:, 0]) & (dy < span[:, 1]) & (dz < span[:, 2])
                c = glo[m] + np.array([dx, dy, dz])
                cells.append(c)
                owners.append(np.flatnonzero(m))
    cells = np.concatenate(cells)
    owners = np.concatenate(owners)
    key = (cells[:, 0] * 73856093) ^ (cells[:, 1] * 19349663) ^ (cells[:, 2] * 83492791)
    order = np.argsort(key, kind="stable")
    key = key[order]
    owners = owners[order]
    starts = np.flatnonzero(np.r_[True, key[1:] != key[:-1]])
    ends = np.r_[starts[1:], len(key)]
    is_face = np.isin(pool, faces)
    # every pair inside every cell, generated in one go: the element at local index i of a
    # cell of size c pairs with the c-1-i elements after it (cells are contiguous in `owners`)
    size = ends - starts
    pos = np.arange(len(key))
    local = pos - np.repeat(starts, size)
    rep = np.repeat(size, size) - 1 - local
    total = int(rep.sum())
    if total == 0:
        return np.zeros((0, 2), np.int64)
    first = np.repeat(pos, rep)
    step = np.arange(total) - np.repeat(np.cumsum(rep) - rep, rep)
    second = first + 1 + step
    pa = owners[first]; pb = owners[second]
    m = is_face[pa] | is_face[pb]
    pa = pa[m]; pb = pb[m]
    if len(pa) == 0:
        return np.zeros((0, 2), np.int64)
    pairs = np.unique(np.sort(np.stack([pa, pb], 1), axis=1), axis=0)
    a = pool[pairs[:, 0]]; b = pool[pairs[:, 1]]
    # box overlap prefilter
    ov = np.all((lo[pairs[:, 0]] <= hi[pairs[:, 1]] + 1e-12) & (lo[pairs[:, 1]] <= hi[pairs[:, 0]] + 1e-12), axis=1)
    a = a[ov]; b = b[ov]
    hit = np.zeros(len(a), bool)
    chunk = 2_000_000
    for i in range(0, len(a), chunk):
        hit[i:i + chunk] = tri_tri_intersections(V, F, a[i:i + chunk], b[i:i + chunk], strict=strict)
    return np.stack([a[hit], b[hit]], 1)
