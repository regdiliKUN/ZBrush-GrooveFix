"""Groove analysis for GrooveFix.

Pipeline for one masked stretch (a connected component of the selection):

1. Spine.  The selected strip, grown a little past the mask, is parameterised
   along its length by graph distances from its two far ends. Stations are
   placed every ~h/2 along it; each station gets a frame (t along the groove,
   n out of the surface, b across the groove) from the centroid and the mean
   normal of the band of vertices at that parameter.
2. Cross-sections.  The signed distance of the mesh is sampled on a 2D grid in
   each station's (b, n) plane. A morphological closing of the material with a
   disk marks the "pocket": air that lies inside a concavity. The pocket
   component at the centre is the groove; air pockets sealed off underneath by
   material are tunnels (the groove continues under a bridge).
3. Classification.  Stations whose groove is open and about as deep as the
   deepest ones are references. The others inside the mask are damaged:
   filled (shallow, walls fused at the bottom), bridged (a tunnel under fused
   lips) or bumpy (walls with local lumps sticking into the gap).
4. Walls.  For every station the left/right wall positions are tabulated
   against normalised depth (0 = rim, 1 = bottom). Trustworthy walls (all of a
   reference station; the upper walls and tunnel walls of a damaged one, minus
   lumps) are kept, the rest is filled in by solving Laplace's equation over
   (station, depth) so the missing walls blend smoothly into the references
   on both sides and close at the interpolated bottom.
5. The resulting groove (slightly inset from the walls) is the volume that the
   carve step removes from the mesh.
"""
import numpy as np
from scipy import ndimage, sparse
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

import meshutil

GOOD, FILLED, BRIDGE, BUMP, OUTSIDE, NOGROOVE = 0, 1, 2, 3, 4, 5
CROSS = np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], bool)


class Params:
    def __init__(self, depth_pct=100.0, width_pct=100.0, eps_h=0.10, levels=40, debug_dir=None):
        self.depth = max(10.0, min(300.0, float(depth_pct))) / 100.0
        self.width = max(10.0, min(300.0, float(width_pct))) / 100.0
        self.eps_h = eps_h
        self.levels = levels
        self.debug_dir = debug_dir


class Flag:
    def __init__(self, point, code, text_zh, text_en, text_ja=None):
        self.point = np.asarray(point, float)
        self.code = code
        self.zh = text_zh
        self.en = text_en
        self.ja = text_ja or text_en

    def text(self, lang):
        return {"zh": self.zh, "ja": self.ja}.get(lang, self.en)


class Segment:
    """Result of the analysis of one masked stretch."""
    ok = False
    error = None


# ---------------------------------------------------------------- utilities
def _smooth1d(x, sigma, valid=None):
    """Gaussian smoothing along axis 0 that ignores invalid entries."""
    x = np.asarray(x, float)
    if valid is None:
        valid = np.isfinite(x).all(axis=tuple(range(1, x.ndim))) if x.ndim > 1 else np.isfinite(x)
    if sigma <= 0 or valid.sum() == 0:
        return x.copy()
    w = valid.astype(float)
    xs = np.where(valid.reshape((-1,) + (1,) * (x.ndim - 1)), x, 0.0)
    num = ndimage.gaussian_filter1d(xs * w.reshape((-1,) + (1,) * (x.ndim - 1)), sigma, axis=0, mode="nearest")
    den = ndimage.gaussian_filter1d(w, sigma, mode="nearest")
    out = num / np.maximum(den, 1e-12).reshape((-1,) + (1,) * (x.ndim - 1))
    return out


def _interp_missing(s, y, known):
    """Linear interpolation of y over s from known entries (constant beyond ends)."""
    y = np.asarray(y, float).copy()
    if known.sum() == 0:
        return y, False
    if known.sum() == 1:
        y[~known] = y[known][0]
        return y, True
    if y.ndim == 1:
        y[~known] = np.interp(s[~known], s[known], y[known])
    else:
        for c in range(y.shape[1]):
            y[~known, c] = np.interp(s[~known], s[known], y[known, c])
    return y, True


def _cross(pa, pb, ua, ub):
    """Zero crossing between a material sample (pa<0 at ua) and an air sample (pb>=0 at ub)."""
    den = pa - pb
    t = pa / den if den != 0 else 0.5
    t = min(max(t, 0.0), 1.0)
    return ua + t * (ub - ua)


def _runs_1d(row, c):
    """[l, r] of the True run in a boolean row containing column c."""
    left = np.flatnonzero(~row[:c + 1][::-1])
    l = c - (left[0] if len(left) else c + 1) + 1
    right = np.flatnonzero(~row[c:])
    r = c + (right[0] if len(right) else len(row) - c) - 1
    return l, r


# ---------------------------------------------------------------- 2D section
def closing_pocket(A, rho_px):
    """Air inside the morphological closing of material A (rows = z up, cols = u)."""
    pad = int(np.ceil(rho_px)) + 2
    Ap = np.pad(A, pad, mode="edge")
    Ap[:pad, :] = True      # below the window: inside the body
    Ap[-pad:, :] = False    # above the window: open air
    d_air = ndimage.distance_transform_edt(~Ap)
    dil = d_air <= rho_px
    d_dil = ndimage.distance_transform_edt(dil)
    closed = (d_dil > rho_px) | Ap
    closed = closed[pad:-pad, pad:-pad]
    return closed & ~A, ~closed


def scan_component(comp, A, phi, us, r0, c0):
    """Walk up a pocket component from (r0, c0) and record its interval per row."""
    Nz, Nu = comp.shape
    rows = []
    c = c0
    for r in range(r0, Nz):
        row = comp[r]
        if not row[c]:
            found = False
            for d in (1, -1, 2, -2, 3, -3):
                cc = c + d
                if 0 <= cc < Nu and row[cc]:
                    c = cc
                    found = True
                    break
            if not found:
                break
        l, rr = _runs_1d(row, c)
        wl = l - 1 >= 0 and A[r, l - 1]
        wr = rr + 1 < Nu and A[r, rr + 1]
        uL = _cross(phi[r, l - 1], phi[r, l], us[l - 1], us[l]) if wl else np.nan
        uR = _cross(phi[r, rr + 1], phi[r, rr], us[rr + 1], us[rr]) if wr else np.nan
        rows.append((r, uL, uR, wl, wr, l, rr))
        if not wl and not wr:
            break
        c = (l + rr) // 2
    return rows


def analyze_section(phi, us, zs, rho, cband, uc=0.0):
    """Measure the groove in one cross-section.

    phi: (Nz, Nu) signed distance (negative = material), rows ascending z.
    Returns a dict with the rim (lid) height, the open pocket floor, tunnels and
    per-row wall positions (NaN where the row is not part of the groove).
    """
    Nz, Nu = phi.shape
    du = us[1] - us[0]
    A = phi < 0
    P, O = closing_pocket(A, rho / du)
    lab, nlab = ndimage.label(P, structure=CROSS)
    res = dict(has_open=False, z_lid=np.nan, z_floor=np.nan, u_floor=np.nan, tunnels=[],
               uL=np.full(Nz, np.nan), uR=np.full(Nz, np.nan), src=np.zeros(Nz, np.int8),
               touches_bottom=False, lid_center=np.nan, opening=np.nan, P=P, A=A, lab=lab,
               z_rim=np.nan)
    band = np.abs(us - uc) <= cband
    if nlab == 0 or not band.any():
        # flat / convex: rim at the top of the material over the centre column
        col = np.argmin(np.abs(us - uc))
        mat = np.flatnonzero(A[:, col])
        if len(mat):
            res["z_lid"] = zs[mat[-1]] + 0.5 * (zs[1] - zs[0])
        res["z_rim"] = _shoulder_level(A, P, phi, us, zs, uc, cband)
        return res
    Od = ndimage.binary_dilation(O, structure=CROSS)
    open_ids = set(np.unique(lab[Od & P]).tolist()) - {0}
    sub = lab[:, band]
    ids_in_band = set(np.unique(sub).tolist()) - {0}
    cols = np.flatnonzero(band)

    def lowest_in_band(cid):
        rr, cc = np.nonzero(sub == cid)
        if len(rr) == 0:
            return None
        k = np.lexsort((np.abs(us[cols[cc]] - uc), rr))[0]
        return rr[k], cols[cc[k]]

    best = None
    for cid in ids_in_band & open_ids:
        lo = lowest_in_band(cid)
        if lo is not None and (best is None or lo[0] < best[1][0]):
            best = (cid, lo)
    floor_row = Nz
    if best is not None:
        cid, (r0, c0) = best
        comp = lab == cid
        rows = scan_component(comp, A, phi, us, r0, c0)
        res["has_open"] = True
        res["z_floor"] = zs[r0]
        res["u_floor"] = us[c0]
        res["touches_bottom"] = r0 == 0
        floor_row = r0
        lid_r = None
        for (r, uL, uR, wl, wr, l, rr) in rows:
            if wl and wr:
                res["uL"][r] = uL
                res["uR"][r] = uR
                res["src"][r] = 1
            else:
                if lid_r is None:
                    lid_r = r
                if wl:
                    res["uL"][r] = uL
                    res["src"][r] = 1
                if wr:
                    res["uR"][r] = uR
                    res["src"][r] = 1
                if not (wl or wr):
                    break
        if lid_r is None:
            lid_r = rows[-1][0] + 1 if rows else r0
        res["z_lid"] = zs[min(lid_r, Nz - 1)] - 0.5 * (zs[1] - zs[0])
        # opening: width of the last two-wall row
        both = np.flatnonzero(np.isfinite(res["uL"]) & np.isfinite(res["uR"]))
        if len(both):
            top = both[-1]
            res["opening"] = res["uR"][top] - res["uL"][top]
            res["lid_center"] = 0.5 * (res["uR"][top] + res["uL"][top])
    else:
        col = np.argmin(np.abs(us - uc))
        mat = np.flatnonzero(A[:, col])
        if len(mat):
            res["z_lid"] = zs[mat[-1]] + 0.5 * (zs[1] - zs[0])
            floor_row = mat[-1] + 1
    # rim level: a line fitted to the surface beside the groove (the shoulders),
    # read at the groove centre. Unlike the closing's lid it does not sag into a
    # wide opening, so intact and fused stations are measured from the same level.
    res["z_rim"] = _shoulder_level(A, P, phi, us, zs, uc, cband)
    # tunnels: sealed pockets in the band below the open floor
    for cid in ids_in_band - open_ids:
        lo = lowest_in_band(cid)
        if lo is None:
            continue
        r0, c0 = lo
        comp = lab == cid
        if comp.sum() < 3 or r0 >= floor_row:
            continue
        rows = scan_component(comp, A, phi, us, r0, c0)
        top_r = rows[-1][0] if rows else r0
        if top_r >= floor_row:
            continue
        for (r, uL, uR, wl, wr, l, rr) in rows:
            if res["src"][r] == 0:
                if wl:
                    res["uL"][r] = uL
                if wr:
                    res["uR"][r] = uR
                res["src"][r] = 2
        res["tunnels"].append(dict(z_bot=zs[r0], z_top=zs[top_r] + 0.5 * (zs[1] - zs[0]), u_bot=us[c0],
                                   touches_bottom=r0 == 0))
    return res


def _shoulder_level(A, P, phi, us, zs, uc, cband):
    Nz, Nu = A.shape
    has = A.any(axis=0)
    top_i = Nz - 1 - np.argmax(A[::-1, :], axis=0)
    ok = has & (top_i < Nz - 1) & ~P.any(axis=0) & (np.abs(us - uc) > 0.5 * cband)
    if ok.sum() < 3:
        return np.nan
    cols = np.flatnonzero(ok)
    zt = np.empty(len(cols))
    for n, c in enumerate(cols):
        r = top_i[c]
        zt[n] = _cross(phi[r, c], phi[r + 1, c], zs[r], zs[r + 1])
    left = us[cols] < uc
    right = ~left
    if left.sum() >= 2 and right.sum() >= 2:
        # nearest few columns on each side carry the most weight
        def side(m):
            u = us[cols][m]
            z = zt[m]
            o = np.argsort(np.abs(u - uc))[:max(2, min(len(u), 6))]
            return np.median(u[o]), np.median(z[o])
        ul, zl = side(left)
        ur, zr = side(right)
        if ur - ul > 1e-9:
            return zl + (zr - zl) * (uc - ul) / (ur - ul)
        return 0.5 * (zl + zr)
    o = np.argsort(np.abs(us[cols] - uc))[:6]
    return float(np.median(zt[o]))


# ---------------------------------------------------------------- spine
def build_stations(ctx, S, h, debug=None):
    """Stations along the selected strip S (bool per vertex)."""
    V, E, vn, va = ctx.V, ctx.E, ctx.vn, ctx.va
    idxS = np.flatnonzero(S)
    # length and width of the mask strip
    d0 = meshutil.graph_distances(V, E, idxS[0], subset=S)
    a = np.flatnonzero(S)[np.argmax(np.where(S, np.where(np.isfinite(d0), d0, -1), -1)[S])]
    da = meshutil.graph_distances(V, E, a, subset=S)
    da_s = np.where(S & np.isfinite(da), da, -1)
    b = int(np.argmax(da_s))
    L_sel = float(da_s[b])
    area_sel = float(va[S].sum())
    W_sel = area_sel / max(L_sel, h)
    # grow past the mask so the stations reach intact groove beyond both ends
    grow = max(4.0 * h, 1.0 * W_sel)
    dg = meshutil.graph_distances(V, E, idxS, limit=grow * 1.05)
    G = np.isfinite(dg) & (dg <= grow)
    # far ends of the grown strip, seeded from the mask's ends
    da = meshutil.graph_distances(V, E, a, subset=G)
    a2 = int(np.argmax(np.where(G & np.isfinite(da), da, -1)))
    da = meshutil.graph_distances(V, E, a2, subset=G)
    b2 = int(np.argmax(np.where(G & np.isfinite(da), da, -1)))
    db = meshutil.graph_distances(V, E, b2, subset=G)
    L = float(da[b2])
    ok = G & np.isfinite(da) & np.isfinite(db)
    s_v = 0.5 * (da - db + L)
    ds = max(0.5 * h, L / 260.0)
    n_st = int(np.floor(L / ds)) + 1
    s_k = np.linspace(0.0, L, n_st)
    half = max(0.5 * ds, 0.6 * h)
    vid = np.flatnonzero(ok)
    sv = s_v[vid]
    order = np.argsort(sv)
    vid = vid[order]
    sv = sv[order]
    lo = np.searchsorted(sv, s_k - half)
    hi = np.searchsorted(sv, s_k + half)
    C = np.full((n_st, 3), np.nan)
    Nn = np.full((n_st, 3), np.nan)
    insel = np.zeros(n_st)
    for k in range(n_st):
        ids = vid[lo[k]:hi[k]]
        if len(ids) == 0:
            continue
        w = va[ids]
        C[k] = (V[ids] * w[:, None]).sum(0) / w.sum()
        nn = (vn[ids] * w[:, None]).sum(0)
        Nn[k] = nn / max(np.linalg.norm(nn), 1e-12)
        insel[k] = (w * S[ids]).sum() / w.sum()
    valid = np.isfinite(C[:, 0])
    if valid.sum() < 4:
        return None
    C, _ = _interp_missing(s_k, C, valid)
    Nn, _ = _interp_missing(s_k, Nn, valid)
    sig = max(1.5 * h, 0.25 * W_sel) / ds
    C = _smooth1d(C, sig)
    Nn = _smooth1d(Nn, sig)
    T = np.gradient(C, s_k, axis=0)
    T /= np.maximum(np.linalg.norm(T, axis=1), 1e-12)[:, None]
    Nn = Nn - (Nn * T).sum(1)[:, None] * T
    Nn /= np.maximum(np.linalg.norm(Nn, axis=1), 1e-12)[:, None]
    B = np.cross(T, Nn)
    # lateral width of the mask at stations inside it
    widths = []
    for k in range(0, n_st, max(1, n_st // 60)):
        ids = vid[lo[k]:hi[k]]
        ids = ids[S[ids]]
        if len(ids) < 4:
            continue
        u = (V[ids] - C[k]) @ B[k]
        widths.append(np.percentile(u, 95) - np.percentile(u, 5))
    W = float(np.median(widths)) if widths else W_sel
    W = max(W, 4.0 * h)
    return dict(s=s_k, C=C, T=T, N=Nn, B=B, insel=insel, L=L, W=W, W_sel=W_sel, L_sel=L_sel, ds=ds)


def sample_sections(sdf, P, B, N, us, zs, chunk_pts=3_000_000):
    Ns, Nu, Nz = len(P), len(us), len(zs)
    phi = np.empty((Ns, Nz, Nu))
    fid = np.empty((Ns, Nz, Nu), np.int64)
    per = Nu * Nz
    step = max(1, chunk_pts // per)
    gz, gu = np.meshgrid(zs, us, indexing="ij")
    for k0 in range(0, Ns, step):
        k1 = min(Ns, k0 + step)
        pts = (P[k0:k1, None, None, :] + gz[None, :, :, None] * N[k0:k1, None, None, :]
               + gu[None, :, :, None] * B[k0:k1, None, None, :])
        s, f = sdf.query(pts.reshape(-1, 3))
        phi[k0:k1] = s.reshape(k1 - k0, Nz, Nu)
        fid[k0:k1] = f.reshape(k1 - k0, Nz, Nu)
    return phi, fid


def _grid(lo, hi, step, cap):
    n = int(np.ceil((hi - lo) / step)) + 1
    if n > cap:
        n = cap
    return np.linspace(lo, hi, n)


# ---------------------------------------------------------------- main analysis
def analyze_segment(ctx, S, params, sdf, seg_id=0, log=print, reference=False):
    h = ctx.h
    seg = Segment()
    seg.flags = []
    st = build_stations(ctx, S, h)
    if st is None:
        seg.error = "SHORT"
        return seg
    s, C, T, N, B = st["s"], st["C"], st["T"], st["N"], st["B"]
    W = st["W"]
    Ns = len(s)
    log("segment %d: %d stations over %.4g, mask width %.4g, h %.4g" % (seg_id, Ns, st["L"], W, h))

    # ---------------- pass 1: coarse sections around the band centroids
    U1 = max(4 * h, 0.8 * W)
    Zu1 = max(3 * h, 0.8 * W)
    Zd1 = max(8 * h, 2.0 * W)
    d1 = max(h / 3.0, 2 * U1 / 110.0, (Zu1 + Zd1) / 170.0)
    us1 = np.arange(-U1, U1 + 0.5 * d1, d1)
    zs1 = np.arange(-Zd1, Zu1 + 0.5 * d1, d1)
    phi1, _ = sample_sections(sdf, C, B, N, us1, zs1)
    rho1 = max(2.5 * h, 0.5 * W)
    cband1 = max(1.5 * h, 0.3 * U1)
    sec1 = [analyze_section(phi1[k], us1, zs1, rho1, cband1) for k in range(Ns)]
    D1 = np.full(Ns, np.nan)
    ub1 = np.full(Ns, np.nan)
    zb1 = np.full(Ns, np.nan)
    lid1 = np.array([r["z_lid"] for r in sec1])
    lidc1 = np.full(Ns, np.nan)
    opening1 = np.full(Ns, np.nan)
    for k, r in enumerate(sec1):
        if r["has_open"] and not r["tunnels"]:
            D1[k] = r["z_lid"] - r["z_floor"]
            ub1[k] = r["u_floor"]
            zb1[k] = r["z_floor"]
            lidc1[k] = r["lid_center"]
            opening1[k] = r["opening"]
    Dsm = ndimage.median_filter(np.nan_to_num(D1, nan=0.0), size=5, mode="nearest")
    Dref1 = float(np.max(Dsm)) if np.isfinite(Dsm).any() else 0.0
    good1 = np.isfinite(D1) & (D1 >= max(1.2 * h, 0.5 * Dref1))
    if good1.sum() == 0 or Dref1 < 1.0 * h:
        seg.error = "NOGROOVE"
        seg.where = C[Ns // 2]
        return seg
    # lateral centre of the groove: bottom position at good stations
    uc, _ = _interp_missing(s, np.where(good1, ub1, np.nan), good1)
    uc = _smooth1d(uc, max(1.0, 1.0 * h / st["ds"]))
    # tilt of the groove axis (bottom -> rim centre), only where both are known
    tilt_ok = good1 & np.isfinite(lidc1)
    tilt = np.zeros(Ns)
    if tilt_ok.sum() >= 1:
        tt = np.arctan2(lidc1 - ub1, np.maximum(lid1 - zb1, 1e-9))
        tt = np.clip(np.where(tilt_ok, tt, 0.0), -np.radians(40), np.radians(40))
        # measured tilt only where the groove is intact; damaged stretches keep the
        # surface normal (a tilt carried across a long fused stretch slants the carve)
        tilt = _smooth1d(np.where(tilt_ok, tt, 0.0), max(1.0, 1.5 * h / st["ds"]))
    lid1f, _ = _interp_missing(s, lid1, np.isfinite(lid1))
    lid1f = _smooth1d(lid1f, max(1.0, 1.0 * h / st["ds"]))
    # new frames: origin on the rim above the groove centre, n along the groove axis
    P2 = C + uc[:, None] * B + lid1f[:, None] * N
    ct, sn = np.cos(tilt), np.sin(tilt)
    N2 = ct[:, None] * N + sn[:, None] * B
    N2 /= np.linalg.norm(N2, axis=1)[:, None]
    # re-derive the tangent from the shifted origins (keeps the frame consistent)
    T2 = np.gradient(_smooth1d(P2, max(1.0, 1.0 * h / st["ds"])), s, axis=0)
    T2 /= np.maximum(np.linalg.norm(T2, axis=1), 1e-12)[:, None]
    N2 = N2 - (N2 * T2).sum(1)[:, None] * T2
    N2 /= np.maximum(np.linalg.norm(N2, axis=1), 1e-12)[:, None]
    B2 = np.cross(T2, N2)

    # ---------------- pass 2: fine sections in the groove frames
    open_w = np.nanmax(opening1[good1]) if np.isfinite(opening1[good1]).any() else W * 0.5
    Dmax = float(np.nanmax(D1[good1]))
    deep_hint = any(sec1[k]["touches_bottom"] for k in np.flatnonzero(good1))
    U2 = max(3.5 * h, 0.6 * open_w + 2.0 * h, 0.45 * W)
    Zu2 = max(2.0 * h, 0.3 * U2)
    Zd2 = Dmax * (2.0 if deep_hint else 1.3) + 2.5 * h
    d2 = max(h / 5.0, 2 * U2 / 170.0, (Zu2 + Zd2) / 240.0)
    us2 = np.arange(-U2, U2 + 0.5 * d2, d2)
    zs2 = np.arange(-Zd2, Zu2 + 0.5 * d2, d2)
    phi2, fid2 = sample_sections(sdf, P2, B2, N2, us2, zs2)
    rho2 = min(max(0.7 * open_w, 2.0 * h), 0.9 * U2)
    cband2 = max(1.0 * h, 0.3 * open_w, 2.5 * d2)
    sec2 = [analyze_section(phi2[k], us2, zs2, rho2, cband2) for k in range(Ns)]

    lid = np.array([r["z_rim"] if np.isfinite(r["z_rim"]) else r["z_lid"] for r in sec2])
    lid_ok = np.isfinite(lid)
    if lid_ok.sum() < 2:
        seg.error = "NOGROOVE"
        seg.where = P2[Ns // 2]
        return seg
    lid, _ = _interp_missing(s, lid, lid_ok)
    lid = ndimage.median_filter(lid, size=5, mode="nearest")
    lid = _smooth1d(lid, max(1.0, 0.75 * h / st["ds"]))

    has_open = np.array([r["has_open"] for r in sec2])
    tun = [r["tunnels"] for r in sec2]
    has_tun = np.array([bool(t) for t in tun])
    touch = np.array([r["touches_bottom"] for r in sec2])
    # station inside the mask: some selected area in its band; short gaps closed
    ins = ndimage.gaussian_filter1d(st["insel"], max(1.0, 0.5 * h / st["ds"]), mode="nearest") >= 0.08
    gap_len = max(1, int(round(2.5 * h / st["ds"])))
    ins = ndimage.binary_closing(np.pad(ins, gap_len, mode="edge"),
                                 structure=np.ones(2 * gap_len + 1, bool))[gap_len:-gap_len]
    insel = ins
    dz = zs2[1] - zs2[0]
    w_thr = 0.35 * h      # the groove "ends" where it gets narrower than this
    mf = 1.5 * h          # fused fillet zone above a fill floor / below a bridge
    Ja = len(zs2) + 2
    dgrid = dz * np.arange(Ja)

    # ---------------- wall tables at absolute depth below the rim
    def table(k, rows_ok):
        r = sec2[k]
        drow = lid[k] - zs2
        outL = np.full(Ja, np.nan)
        outR = np.full(Ja, np.nan)
        for out, arr in ((outL, r["uL"]), (outR, r["uR"])):
            rows = np.flatnonzero(rows_ok & np.isfinite(arr))
            if len(rows) < 2:
                continue
            o = np.argsort(drow[rows])
            rr = rows[o]
            dr = drow[rr]
            vv = arr[rr]
            for i in range(len(rr) - 1):
                if abs(rr[i + 1] - rr[i]) != 1:
                    continue
                j0 = int(np.ceil(dr[i] / dz - 1e-9))
                j1 = int(np.floor(dr[i + 1] / dz + 1e-9))
                for j in range(max(j0, 0), min(j1, Ja - 1) + 1):
                    f = (dgrid[j] - dr[i]) / max(dr[i + 1] - dr[i], 1e-12)
                    out[j] = vv[i] + f * (vv[i + 1] - vv[i])
        return outL, outR

    def eff_depth(tL, tR, j_start=0):
        """Depth where the gap first narrows below w_thr (sub-step), scanning down."""
        gap = tR - tL
        seen = False
        last = None
        for j in range(j_start, Ja):
            if np.isfinite(gap[j]):
                if gap[j] < w_thr:
                    if last is None:
                        return dgrid[j]
                    g0 = gap[last]
                    f = (g0 - w_thr) / max(g0 - gap[j], 1e-12)
                    return dgrid[last] + f * (dgrid[j] - dgrid[last])
                seen = True
                last = j
            elif seen:
                return dgrid[last] if last is not None else np.nan
        return dgrid[last] if last is not None else np.nan

    all_rows = np.ones(len(zs2), bool)
    TL = np.full((Ns, Ja), np.nan)
    TR = np.full((Ns, Ja), np.nan)
    Deff_meas = np.full(Ns, np.nan)
    Dtun = np.full(Ns, np.nan)
    for k in range(Ns):
        r = sec2[k]
        tL, tR = table(k, r["src"] == 1)
        TL[k], TR[k] = tL, tR
        if has_open[k]:
            Deff_meas[k] = eff_depth(tL, tR)
            if not np.isfinite(Deff_meas[k]):
                Deff_meas[k] = lid[k] - r["z_floor"]
        if has_tun[k]:
            uL2, uR2 = table(k, r["src"] == 2)
            gap = uR2 - uL2
            if np.isfinite(gap).any():
                jw = int(np.nanargmax(gap))
                Dtun[k] = eff_depth(uL2, uR2, jw)
    cand = has_open & ~has_tun & ~touch & np.isfinite(Deff_meas)
    Dref = float(np.percentile(Deff_meas[cand], 85)) if cand.any() else 0.0
    # intact = clearly a groove (absolute floor, removes fused stations) and about as
    # deep as the deepest groove NEARBY: a crease may get shallower toward its ends,
    # so a global threshold would call those ends damaged
    Dc = np.where(cand, Deff_meas, 0.0)
    Dsm = ndimage.median_filter(Dc, size=3, mode="nearest")
    win = max(2, int(round(max(4.0 * h, 1.2 * Dref) / st["ds"])))
    Dloc = ndimage.maximum_filter1d(Dsm, 2 * win + 1, mode="nearest")
    good = cand & (Deff_meas >= max(1.2 * h, 0.45 * Dref)) & (Deff_meas >= 0.75 * Dloc)
    seg.dbg_D = (Deff_meas.copy(), Dloc.copy(), cand.copy(), np.array([len(t) for t in tun]))
    # a few "intact" stations inside a damaged stretch are noise, not references
    isl = max(1, int(round(1.5 * h / st["ds"])))
    for (a0, a1) in _runs(good):
        if a1 - a0 + 1 <= isl and a0 > 0 and a1 < Ns - 1 and not good[a0 - 1] and not good[a1 + 1]                 and insel[a0 - 1] and insel[a1 + 1] and cand[a0 - 1] | (Dc[a0 - 1] == 0)                 and Deff_meas[a0:a1 + 1].max() < 0.75 * Dref:
            good[a0:a1 + 1] = False
    state = np.full(Ns, OUTSIDE)
    state[good] = GOOD
    dmg = insel & ~good
    state[dmg & has_tun] = BRIDGE
    state[dmg & (state == OUTSIDE)] = FILLED
    if reference:
        # sections come from the reference (pre-DynaMesh) mesh: its groove is the
        # target everywhere inside the mask, so every masked station gets carved
        good = has_open & ~has_tun & np.isfinite(Deff_meas) & (Deff_meas >= 1.0 * h)
        state = np.full(Ns, OUTSIDE)
        state[good] = GOOD
        state[insel & good] = FILLED
    if good.sum() == 0:
        seg.error = "NOREF"
        seg.where = P2[Ns // 2]
        return seg

    # ---------------- depth and lateral position along the spine
    Dk = np.where(good, Deff_meas, np.nan)
    if good.sum() >= 5:
        # the measured depth of neighbouring references jitters a little: median it
        idx_g = np.flatnonzero(good)
        vals = Dk[idx_g]
        Dk[idx_g] = ndimage.median_filter(vals, size=5, mode="nearest")
    Dint, _ = _interp_missing(s, Dk, good)
    use_t = (state == BRIDGE) & np.isfinite(Dtun) & (Dtun >= 0.8 * Dint)
    Dk = np.where(use_t, Dtun, Dk)
    known_D = good | use_t
    D, _ = _interp_missing(s, Dk, known_D)
    D = np.maximum(D, 1.5 * h)
    # lateral position of the groove: its bottom at references, the tunnel under a
    # bridge, and the seam dip that DynaMesh usually leaves on a fused stretch
    ubot = np.full(Ns, np.nan)
    wts = np.zeros(Ns)
    Dfloor = np.where(has_open, lid - np.array([r["z_floor"] for r in sec2]), 0.0)
    for k in range(Ns):
        if good[k]:
            ubot[k] = sec2[k]["u_floor"]
            wts[k] = 1.0
        elif use_t[k]:
            t = min(tun[k], key=lambda q: q["z_bot"])
            ubot[k] = t["u_bot"]
            wts[k] = 1.0
        elif state[k] == FILLED and has_open[k] and Dfloor[k] >= 0.12 * h:
            ubot[k] = sec2[k]["u_floor"]
            wts[k] = 0.35
    known_c = np.isfinite(ubot)
    ubot, _ = _interp_missing(s, ubot, known_c)
    sig_c = max(1.0, 2.0 * h / st["ds"])
    num = ndimage.gaussian_filter1d(ubot * np.maximum(wts, 0.05), sig_c, mode="nearest")
    den = ndimage.gaussian_filter1d(np.maximum(wts, 0.05), sig_c, mode="nearest")
    ubot = num / den

    # ---------------- trusted wall rows
    trustTL = np.full((Ns, Ja), np.nan)
    trustTR = np.full((Ns, Ja), np.nan)
    for k in range(Ns):
        r = sec2[k]
        if reference or state[k] == GOOD:
            ok = r["src"] == 1
        elif state[k] in (FILLED, BRIDGE):
            # damage starts where the gap first gets narrower than w_thr (a lump or the
            # fused fillet), which may lie well above the pocket floor
            z_cut = r["z_floor"] if r["has_open"] else np.inf
            if np.isfinite(Deff_meas[k]):
                z_cut = max(z_cut, lid[k] - Deff_meas[k])
            ok = (r["src"] == 1) & (zs2 >= z_cut + mf)
            for t in tun[k]:
                ok |= (r["src"] == 2) & (zs2 <= t["z_top"] - mf) & (zs2 >= t["z_bot"])
        else:
            continue
        a_, b_ = table(k, ok)
        trustTL[k] = a_
        trustTR[k] = b_
        # never deeper than this station's groove depth
        cut = dgrid > D[k] + 0.5 * dz
        trustTL[k, cut] = np.nan
        trustTR[k, cut] = np.nan

    # ---------------- lumps: walls bulging into the gap compared with BOTH neighbours,
    # at the same absolute depth
    m = max(3, int(round(2.5 * h / st["ds"])))
    bump_tab = np.zeros((Ns, Ja), bool)
    bump_dev = np.zeros(Ns)
    side_hit = np.zeros((Ns, 2), bool)
    gap_med = np.nanmedian(trustTR - trustTL, axis=0)
    for si, (arr, sign) in enumerate(((trustTL, 1.0), (trustTR, -1.0))):
        for j in range(Ja):
            col = arr[:, j]
            fin = np.isfinite(col)
            if fin.sum() < 2 * m:
                continue
            g = gap_med[j] if np.isfinite(gap_med[j]) else h
            tau = max(0.18 * h, 0.15 * g)
            for k in np.flatnonzero(fin):
                if not (0.12 * D[k] <= dgrid[j] <= 0.92 * D[k]):
                    continue
                left = col[max(0, k - m):k]
                right = col[k + 1:k + m + 1]
                left = left[np.isfinite(left)]
                right = right[np.isfinite(right)]
                dl = sign * (col[k] - np.median(left)) if len(left) >= 2 else None
                dr = sign * (col[k] - np.median(right)) if len(right) >= 2 else None
                if dl is not None and dr is not None:
                    hit = dl > tau and dr > tau
                elif dl is not None or dr is not None:
                    one = dl if dl is not None else dr
                    n_one = len(left) if dl is not None else len(right)
                    hit = n_one >= max(2, m // 2) and one > 1.5 * tau
                else:
                    hit = False
                if hit:
                    bump_tab[k, j] = True
                    side_hit[k, si] = True
                    bump_dev[k] = max(bump_dev[k], max(v for v in (dl, dr) if v is not None) / h)
    # keep lumps that are clear (big, or moderate over several rows) and that sit inside
    # an intact stretch: next to a fused stretch or a groove end the walls change fast
    # anyway and the stretch's own repair covers them
    rows_k = bump_tab.sum(axis=1)
    m2 = max(2, int(round(2.0 * h / st["ds"])))
    calm = np.array([good[max(0, k - m2):k + m2 + 1].all() and k - m2 >= 0 and k + m2 < Ns for k in range(Ns)])
    clear = ((rows_k >= 2) & (bump_dev >= 0.3)) | (bump_dev >= 0.5)
    fused_near = ndimage.binary_dilation((state == FILLED) | (state == BRIDGE), iterations=m2)
    # a lump right next to a fused stretch is part of that defect: rebuild it with the stretch
    join = clear & good & fused_near & insel & (not reference)
    # a lump's flanks lean into the gap too: widen its footprint by about h each way
    m3 = max(1, int(round(1.0 * h / st["ds"])))
    # every damaged stretch: its flanks (about h each way) lean in as well, so they are
    # rebuilt together with it and the references come from cleaner stations further out
    dmg0 = (state == FILLED) | (state == BRIDGE)
    ext = ndimage.binary_dilation(dmg0, iterations=m3) & ~dmg0 & good & insel & (not reference)
    if join.any() or ext.any():
        join = (ndimage.binary_dilation(join, iterations=m3) | ext) & good & insel
        # never let a join take away the last reference on one side of a stretch
        trial = (state == FILLED) | (state == BRIDGE) | join
        tgood = good & ~join
        for (a0, a1) in _runs(trial):
            if not (a0 > 0 and tgood[a0 - 1] and a1 < Ns - 1 and tgood[a1 + 1]):
                join[a0:a1 + 1] = False
        state[join] = FILLED
        good = good & ~join
        # their walls were read as intact ones (lump included): rebuild them entirely
        trustTL[join] = np.nan
        trustTR[join] = np.nan
    # near the end of the groove only one side has intact neighbours: accept a lump
    # there when exactly ONE wall bulges in (a groove that ends narrows from both walls)
    one_side = np.array([k - m2 >= 0 and good[k - m2:k + 1].all() or k + m2 < Ns and good[k:k + m2 + 1].all()
                         for k in range(Ns)])
    calm2 = good & ~fused_near & one_side & (side_hit[:, 0] ^ side_hit[:, 1])
    bump_ok = clear & (calm | calm2)
    bump_tab[~bump_ok] = False
    if bump_tab.any():
        bump_tab = ndimage.binary_dilation(bump_tab, structure=np.ones((2 * m3 + 1, 3), bool)) & good[:, None]
    seg.bump_rows = bump_tab.sum(axis=1).copy()
    seg.bump_dev = bump_dev
    bump_st = bump_tab.any(axis=1)
    bump_st = ndimage.binary_dilation(bump_st, iterations=1)
    bump_tab = ndimage.binary_dilation(bump_tab, structure=np.ones((3, 3), bool))
    bump_tab &= insel[:, None]
    if reference:
        bump_tab[:] = False
        bump_st[:] = False
    trustTL[bump_tab] = np.nan
    trustTR[bump_tab] = np.nan
    state[(state == GOOD) & bump_st & insel] = BUMP

    # ---------------- normalised table and fill-in
    J = params.levels
    eta = np.linspace(0.0, 1.0, J)
    uL = np.full((Ns, J), np.nan)
    uR = np.full((Ns, J), np.nan)
    for k in range(Ns):
        d_eta = eta * D[k]
        for src_t, dst in ((trustTL, uL), (trustTR, uR)):
            row = src_t[k]
            fin = np.isfinite(row)
            if fin.sum() < 2:
                continue
            j = d_eta / dz
            j0 = np.clip(np.floor(j).astype(int), 0, Ja - 2)
            f = j - j0
            v0 = row[j0]
            v1 = row[j0 + 1]
            val = np.where(np.isfinite(v0) & np.isfinite(v1), v0 + f * (v1 - v0), np.nan)
            dst[k] = val
    # the bottom row closes at the minimum width around the centre
    cc = ubot[:, None]
    uLr = uL - cc
    uRr = uR - cc
    uLr[:, -1] = np.nan
    uRr[:, -1] = np.nan
    uL_f = _inpaint(uLr, np.full(Ns, -0.5 * w_thr), s, eta, D) + cc
    uR_f = _inpaint(uRr, np.full(Ns, 0.5 * w_thr), s, eta, D) + cc
    # smooth the profiles (measurement noise is ~1 pixel); keep the bottom closure
    sig_s = max(0.5, 0.8 * h / st["ds"])
    sig_e = 1.5
    for arr in (uL_f, uR_f):
        sm = ndimage.gaussian_filter(arr, (sig_s, sig_e), mode="nearest")
        arr[:, :-1] = sm[:, :-1]
    cross = uL_f > uR_f
    if cross.any():
        mid = 0.5 * (uL_f + uR_f)
        uL_f = np.where(cross, mid, uL_f)
        uR_f = np.where(cross, mid, uR_f)
    seg.w_thr = w_thr
    # length of the narrow tip below the w_thr level at references (DynaMesh leaves a
    # thin crack there); the carve ends in a V of that length so the bottoms line up
    tips = []
    for k in np.flatnonzero(good):
        df = lid[k] - sec2[k]["z_floor"]
        if np.isfinite(df) and np.isfinite(Deff_meas[k]):
            tips.append(df - Deff_meas[k])
    seg.tip = float(np.clip(np.median(tips), 0.0, 2.0 * h)) if tips else 0.0

    # ---------------- which damaged stretches get carved
    # Only stretches with an intact reference on BOTH sides: a stretch that runs into
    # the end of the analysed range may simply be where the groove ends naturally.
    # (stations with lumps still serve as references: only their lump rows were dropped)
    refok = (state == GOOD) | (state == BUMP)
    damaged = (state == FILLED) | (state == BRIDGE)
    runs = _runs(damaged)
    active = state == BUMP
    for (a0, a1) in runs:
        mid = (a0 + a1) // 2
        p_mid = P2[mid] - 0.5 * D[mid] * N2[mid]
        left_ref = a0 > 0 and refok[a0 - 1]
        right_ref = a1 < Ns - 1 and refok[a1 + 1]
        if reference:
            left_ref = right_ref = True
        if not (left_ref and right_ref):
            end = a0 if not left_ref else a1
            if insel[a0:a1 + 1].mean() > 0.5 and (s[a1] - s[a0]) > 1.5 * h:
                seg.flags.append(Flag(P2[end] - 0.3 * D[end] * N2[end], "ONESIDE",
                                      "沟在这里断了，没有修；如果沟本来还要往前延伸，请把遮罩延长到完好处",
                                      "The groove stops here and was left as is; if it should go on, extend the mask to intact groove",
                                      "溝はここで途切れているので修復していません。続くはずなら、マスクを無傷の所まで延ばしてください"))
            state[a0:a1 + 1] = NOGROOVE
            continue
        active[a0:a1 + 1] = True
        length = s[a1] - s[a0]
        if length > max(14.0 * h, 5.0 * Dref):
            seg.flags.append(Flag(p_mid, "LONG",
                                  "受损段很长，中间的沟形是按两端推算的，请确认",
                                  "Long damaged stretch; the middle follows the two ends, please check",
                                  "損傷区間が長く、中央の溝形は両端から推定しました。確認してください"))
    damaged = (state == FILLED) | (state == BRIDGE) | (state == BUMP)
    # profile of each carved stretch: average shape of the references on its left and
    # right, blended linearly along the stretch; rows that are trustworthy at the
    # station itself (well above the fused zone) are kept, with a short fade below
    nref = max(2, int(round(3.0 * h / st["ds"])))
    relL = uL - ubot[:, None]
    relR = uR - ubot[:, None]
    for (a0, a1) in _runs(active):
        if not ((state[a0:a1 + 1] == FILLED) | (state[a0:a1 + 1] == BRIDGE)).any():
            continue
        Ls = [k for k in range(a0 - 1, max(-1, a0 - 1 - 3 * nref), -1) if refok[k]][:nref]
        Rs = [k for k in range(a1 + 1, min(Ns, a1 + 1 + 3 * nref)) if refok[k]][:nref]
        if not Ls or not Rs:
            continue
        def prof(ids):
            pl = np.nanmean(relL[ids], axis=0)
            pr = np.nanmean(relR[ids], axis=0)
            for p_, sgn in ((pl, -1), (pr, 1)):
                fin = np.isfinite(p_)
                if fin.sum() == 0:
                    p_[:] = sgn * 0.5 * w_thr
                    continue
                p_[~fin] = np.interp(np.flatnonzero(~fin), np.flatnonzero(fin), p_[fin])
            pl[-1] = -0.5 * w_thr
            pr[-1] = 0.5 * w_thr
            return pl, pr
        PLl, PLr = prof(Ls)
        PRl, PRr = prof(Rs)
        sL = s[Ls[0]]
        sR = s[Rs[0]]
        for k in range(a0, a1 + 1):
            t = (s[k] - sL) / max(sR - sL, 1e-9)
            bl = (1 - t) * PLl + t * PRl
            br = (1 - t) * PLr + t * PRr
            for base, loc, dst in ((bl, relL[k], uL_f), (br, relR[k], uR_f)):
                out = base.copy()
                fin = np.flatnonzero(np.isfinite(loc))
                if len(fin):
                    jd = fin.max()
                    out[:jd + 1] = np.where(np.isfinite(loc[:jd + 1]), loc[:jd + 1], base[:jd + 1])
                    dlt = loc[jd] - base[jd]
                    fade = np.clip(1.0 - (eta - eta[jd]) / 0.25, 0.0, 1.0)
                    out[jd + 1:] = base[jd + 1:] + dlt * fade[jd + 1:]
                dst[k] = out + ubot[k]
    # light smoothing along the groove across the stretch boundaries
    for arr in (uL_f, uR_f):
        sm = ndimage.gaussian_filter1d(arr, max(0.5, 0.6 * h / st["ds"]), axis=0, mode="nearest")
        arr[:, :-1] = sm[:, :-1]
    cross2 = uL_f > uR_f
    if cross2.any():
        mid = 0.5 * (uL_f + uR_f)
        uL_f = np.where(cross2, mid, uL_f)
        uR_f = np.where(cross2, mid, uR_f)
        cross = cross | cross2
    # ---------------- user scaling and damage weight
    wdm = ndimage.gaussian_filter1d(active.astype(float), max(1.0, 1.0 * h / st["ds"]), mode="nearest")
    wdm = np.clip(np.maximum(wdm, active), 0, 1)
    Deff = D * (1.0 + (params.depth - 1.0) * wdm)
    cen = 0.5 * (uL_f + uR_f)
    half = 0.5 * (uR_f - uL_f)
    half = half * (1.0 + (params.width - 1.0) * wdm[:, None])
    # a carved slit keeps at least the minimum width down to its bottom
    half = np.maximum(half, 0.5 * w_thr * wdm[:, None])

    # signed distance along the spine to the carved stretches (negative inside),
    # widened by ~2h into the references so the carve starts in open groove
    pad = 2.0 * h
    d_act = np.full(Ns, np.inf)
    okpad = (state == GOOD) | (state == BUMP) | active
    for (a0, a1) in _runs(active):
        # widen into intact groove only (never past the end of the groove)
        b0 = a0
        while b0 > 0 and okpad[b0 - 1] and s[a0] - s[b0 - 1] <= pad:
            b0 -= 1
        b1 = a1
        while b1 < Ns - 1 and okpad[b1 + 1] and s[b1 + 1] - s[a1] <= pad:
            b1 += 1
        lo_s = s[b0]
        hi_s = s[b1]
        d = np.maximum(lo_s - s, s - hi_s)
        d_act = np.minimum(d_act, d)
    seg.d_act = d_act
    if cross.any():
        k = int(np.argmax(cross.sum(1)))
        seg.flags.append(Flag(P2[k] - 0.5 * D[k] * N2[k], "CROSS",
                              "两侧沟壁推算有冲突，这里没刻到底", "Wall estimate conflict, carved shallower here",
                              "両側の溝壁の推定が食い違うため、ここは浅めに彫りました"))

    seg.ok = True
    seg.s, seg.P, seg.T, seg.B, seg.N = s, P2, T2, B2, N2
    seg.lid, seg.D, seg.Deff, seg.eta = lid, D, Deff, eta
    seg.uL, seg.uR = cen - half, cen + half
    seg.state, seg.insel, seg.good = state, insel, good
    seg.wdm = wdm
    seg.h = h
    seg.ds = st["ds"]
    seg.W = W
    seg.open_w = open_w
    seg.Dref = Dref
    seg.sec2 = sec2
    seg.us2, seg.zs2 = us2, zs2
    seg.phi2 = phi2
    seg.stats = dict(
        stations=int(Ns), good=int(good.sum()), filled=int((state == FILLED).sum()),
        bridge=int((state == BRIDGE).sum()), bump=int((state == BUMP).sum()),
        runs_filled=len(_runs(state == FILLED)), runs_bridge=len(_runs(state == BRIDGE)),
        runs_bump=len(_runs(state == BUMP)), length=float(s[-1]), depth_ref=float(Dref),
        damaged_len=float(sum(s[b] - s[a] + st["ds"] for a, b in runs)))
    if params.debug_dir:
        _debug_dump(seg, params.debug_dir, seg_id)
    return seg


def _runs(mask):
    out = []
    k = 0
    n = len(mask)
    while k < n:
        if mask[k]:
            j = k
            while j + 1 < n and mask[j + 1]:
                j += 1
            out.append((k, j))
            k = j + 1
        else:
            k += 1
    return out


def _inpaint(U, cb, s, eta, D, lam=1e-4):
    """Fill NaNs in U (Ns x J) from the known entries; the bottom row is closed at cb.

    Minimises a membrane energy that is stiff along the groove and soft across
    depth (weight lam), so every depth level is interpolated almost linearly
    between the reference stations on both sides of a damaged stretch, while
    trusted local rows still blend in smoothly.
    """
    Ns, J = U.shape
    X = U.copy()
    X[:, -1] = cb
    known = np.isfinite(X)
    unknown = ~known
    nu = int(unknown.sum())
    if nu == 0:
        return X
    idmap = -np.ones((Ns, J), np.int64)
    idmap[unknown] = np.arange(nu)
    ds = np.gradient(s) if Ns > 1 else np.ones(1)
    deta = eta[1] - eta[0]
    rows, cols, vals = [], [], []
    rhs = np.zeros(nu)
    ks, js = np.nonzero(unknown)
    diag = np.zeros(nu)
    for dk, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        k2 = ks + dk
        j2 = js + dj
        inside = (k2 >= 0) & (k2 < Ns) & (j2 >= 0) & (j2 < J)
        kk = np.clip(k2, 0, Ns - 1)
        jj = np.clip(j2, 0, J - 1)
        if dk != 0:
            w = 1.0 / (0.5 * (ds[ks] + ds[kk])) ** 2
        else:
            w = lam / (deta * D[ks]) ** 2
        w = np.where(inside, w, 0.0)
        diag += w
        nb_known = inside & known[kk, jj]
        rhs += np.where(nb_known, w * np.nan_to_num(X[kk, jj]), 0.0)
        nb_unk = inside & unknown[kk, jj]
        rows.append(idmap[ks[nb_unk], js[nb_unk]])
        cols.append(idmap[kk[nb_unk], jj[nb_unk]])
        vals.append(-w[nb_unk])
    rows.append(np.arange(nu))
    cols.append(np.arange(nu))
    vals.append(diag + 1e-12)
    A = sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nu, nu))
    sol = spsolve(A, rhs)
    X[unknown] = sol
    return X


def _debug_dump(seg, outdir, seg_id):
    import os
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return
    os.makedirs(outdir, exist_ok=True)
    Ns = len(seg.s)
    picks = np.unique(np.linspace(0, Ns - 1, 16).astype(int))
    fig, axes = plt.subplots(4, 4, figsize=(16, 16))
    names = {GOOD: "good", FILLED: "filled", BRIDGE: "bridge", BUMP: "bump", OUTSIDE: "out"}
    for ax, k in zip(axes.ravel(), picks):
        phi = seg.phi2[k]
        ext = [seg.us2[0], seg.us2[-1], seg.zs2[0], seg.zs2[-1]]
        ax.imshow((phi < 0).astype(float) + 0.4 * seg.sec2[k]["P"], origin="lower", extent=ext,
                  cmap="Greys", vmin=0, vmax=1.6)
        z = seg.lid[k] - seg.eta * seg.Deff[k]
        ax.plot(seg.uL[k], z, "r-", lw=1)
        ax.plot(seg.uR[k], z, "b-", lw=1)
        ax.axhline(seg.lid[k], color="g", lw=0.5)
        ax.set_title("k=%d %s D=%.2f" % (k, names.get(int(seg.state[k]), "?"), seg.D[k]))
        ax.set_aspect("equal")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, "sections_%d.png" % seg_id), dpi=70)
    plt.close(fig)
    fig, ax = plt.subplots(2, 1, figsize=(12, 6))
    ax[0].plot(seg.s, seg.D, label="D")
    ax[0].plot(seg.s, seg.Deff, label="Deff")
    ax[0].plot(seg.s, seg.state, label="state")
    ax[0].legend()
    im = ax[1].imshow((seg.uR - seg.uL).T, aspect="auto", origin="upper")
    fig.colorbar(im, ax=ax[1])
    fig.savefig(os.path.join(outdir, "profile_%d.png" % seg_id), dpi=70)
    plt.close(fig)
