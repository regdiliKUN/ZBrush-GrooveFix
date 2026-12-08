"""Signed distance queries on a local part of a large mesh."""
import numpy as np
import igl


class LocalSDF:
    """Signed distance to a closed mesh, evaluated near a box.

    Only the triangles within ``margin`` of the box enter the search tree, so
    queries stay fast on multi-million-face meshes. The sign comes from the
    pseudo-normal of the closest feature, which is exact for points whose
    closest surface point lies inside the kept part (true for every point in
    the box when margin >= the box diagonal).
    """

    def __init__(self, V, F, lo, hi, margin, keep_faces=None):
        lo = np.asarray(lo, float) - margin
        hi = np.asarray(hi, float) + margin
        inside = np.all((V >= lo) & (V <= hi), axis=1)
        fsel = inside[F].any(axis=1)
        if keep_faces is not None:
            fsel &= keep_faces
        self.fid = np.flatnonzero(fsel)
        sub = F[self.fid]
        uv, inv = np.unique(sub.ravel(), return_inverse=True)
        self.V = np.ascontiguousarray(V[uv], dtype=np.float64)
        self.F = np.ascontiguousarray(inv.reshape(-1, 3), dtype=np.int64)
        self.vid = uv

    @property
    def empty(self):
        return len(self.F) == 0

    def query(self, P, chunk=1_500_000):
        P = np.ascontiguousarray(P, dtype=np.float64)
        n = len(P)
        S = np.empty(n)
        I = np.empty(n, dtype=np.int64)
        if self.empty:
            S[:] = np.inf
            I[:] = -1
            return S, I
        for i in range(0, n, chunk):
            r = igl.signed_distance(P[i:i + chunk], self.V, self.F,
                                    sign_type=igl.SIGNED_DISTANCE_TYPE_PSEUDONORMAL)
            S[i:i + chunk] = r[0]
            I[i:i + chunk] = r[1]
        return S, self.fid[I]

    def unsigned(self, P, chunk=1_500_000):
        P = np.ascontiguousarray(P, dtype=np.float64)
        n = len(P)
        D = np.full(n, np.inf)
        if self.empty:
            return D
        tree = igl.AABB()
        tree.init(self.V, self.F)
        for i in range(0, n, chunk):
            sq, _, _ = tree.squared_distance(self.V, self.F, P[i:i + chunk])
            D[i:i + chunk] = np.sqrt(np.maximum(sq, 0))
        return D


class WindingSDF:
    """Signed distance with the sign from the generalised winding number.

    Used for the optional reference mesh, which may consist of overlapping or
    slightly open pieces (a sculpt before DynaMesh): inside = winding > 0.5,
    i.e. the union of the pieces.
    """

    def __init__(self, V, F, lo, hi, margin):
        self.Vfull = np.ascontiguousarray(V, dtype=np.float64)
        self.Ffull = np.ascontiguousarray(F, dtype=np.int64)
        self.local = LocalSDF(V, F, lo, hi, margin)

    def query(self, P, chunk=1_000_000):
        P = np.ascontiguousarray(P, dtype=np.float64)
        d = self.local.unsigned(P)
        w = np.empty(len(P))
        for i in range(0, len(P), chunk):
            w[i:i + chunk] = igl.fast_winding_number(self.Vfull, self.Ffull, P[i:i + chunk])
        s = np.where(w > 0.5, -d, d)
        return s, np.full(len(P), -1, np.int64)
