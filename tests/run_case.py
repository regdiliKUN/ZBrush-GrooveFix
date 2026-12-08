"""Run GrooveFix on a synthetic model and measure the result against the truth.

python run_case.py <model> <outdir> [--depth 100] [--width 100] [--ref]
model: knuckle | cloth | hair
"""
import argparse
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "engine"))

import igl  # noqa: E402
import models  # noqa: E402
import objio  # noqa: E402
import meshutil  # noqa: E402
import gf_engine  # noqa: E402

MODELS = {"knuckle": models.Knuckle, "cloth": models.ClothFold, "hair": models.HairParting}


def get_meshes(model, cache_dir, gt_h=0.07, seed=0):
    os.makedirs(cache_dir, exist_ok=True)
    fn = os.path.join(cache_dir, "%s_meshes.npz" % model.name)
    if os.path.isfile(fn):
        z = np.load(fn)
        V, F = z["V"], z["F"]
    else:
        V, F = models.ground_truth(model, h=gt_h)
        Vd, Fd = models.dynamesh(model)
        np.savez_compressed(fn, V=V, F=F, Vd=Vd, Fd=Fd)
    fd = os.path.join(cache_dir, "%s_dyna_s%d.npz" % (model.name, seed))
    if seed == 0:
        z = np.load(fn)
        return V, F, z["Vd"], z["Fd"]
    if os.path.isfile(fd):
        z = np.load(fd)
        return V, F, z["Vd"], z["Fd"]
    Vd, Fd = models.dynamesh(model, seed=seed)
    np.savez_compressed(fd, Vd=Vd, Fd=Fd)
    return V, F, Vd, Fd


def to_quads(V, F):
    """Greedy pairing of triangles into quads (ZBrush DynaMesh output is all quads)."""
    e = np.concatenate([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]])
    t = np.tile(np.arange(len(F)), 3)
    k = np.sort(e, axis=1)
    order = np.lexsort((k[:, 1], k[:, 0]))
    ks = k[order]
    same = np.all(ks[1:] == ks[:-1], axis=1)
    pairs = np.stack([t[order][:-1][same], t[order][1:][same]], 1)
    used = np.zeros(len(F), bool)
    quads = []
    for a, b in pairs.tolist():
        if used[a] or used[b]:
            continue
        A = F[a].tolist(); Bv = F[b].tolist()
        shared = [v for v in A if v in Bv]
        if len(shared) != 2:
            continue
        oa = [v for v in A if v not in shared][0]
        ob = [v for v in Bv if v not in shared][0]
        i = A.index(oa)
        s1, s2 = A[(i + 1) % 3], A[(i + 2) % 3]
        # start the quad at a shared vertex so the 0-2 diagonal is the original edge
        quads.append([s1, ob, s2, oa])
        used[a] = used[b] = True
    tris = F[~used]
    return quads, tris


def ray_first(V, F, O, D):
    tree = igl.AABB()
    tree.init(V, F)
    fid, t, _ = tree.intersect_ray_first(V, F, np.ascontiguousarray(O), np.ascontiguousarray(D))
    t = np.where(fid >= 0, t, np.inf)
    return t


def openness(V, F, samples, offsets=(-0.12, -0.06, 0.0, 0.06, 0.12), up_extra=1.5):
    """Fraction of the true depth a downward ray reaches at each groove sample."""
    O, D, idx = [], [], []
    for i, g in enumerate(samples):
        for o in offsets:
            O.append(g["p"] + g["up"] * (g["depth"] + up_extra) + o * g["across"])
            D.append(-g["up"])
            idx.append(i)
    t = ray_first(V, F, np.array(O), np.array(D))
    idx = np.array(idx)
    depth = np.clip(t - up_extra, 0, None)
    best = np.zeros(len(samples))
    np.maximum.at(best, idx, depth)
    return np.array([min(best[i] / samples[i]["depth"], 1.5) for i in range(len(samples))])


def gap_at(V, F, samples, frac=0.5):
    """Width of the air gap across the groove at a fraction of the depth (0 where fused)."""
    P = np.array([g["p"] + g["up"] * g["depth"] * (1 - frac) for g in samples])
    A = np.array([g["across"] for g in samples])
    w = igl.fast_winding_number(V, F, P)
    tp = ray_first(V, F, P, A)
    tm = ray_first(V, F, P, -A)
    gap = np.where(w < 0.5, np.minimum(tp, 5) + np.minimum(tm, 5), 0.0)
    return gap


def measure(V, F, samples, pix=0.04):
    """Groove depth / centre / tunnel per truth sample, from the mesh's own cross-section."""
    import groove
    from sdf import LocalSDF
    lo = V.min(0)
    hi = V.max(0)
    sdf = LocalSDF(V, F, lo, hi, 1.0)
    out = []
    P = np.array([g["p"] + g["up"] * g["depth"] for g in samples])
    Bv = np.array([g["across"] for g in samples])
    Nv = np.array([g["up"] for g in samples])
    U = 1.6
    us = np.arange(-U, U + 0.5 * pix, pix)
    zmax = max(g["depth"] for g in samples)
    zs = np.arange(-(zmax + 1.2), 0.9 + 0.5 * pix, pix)
    global MEAS_ZS
    MEAS_ZS = zs
    phi, _ = groove.sample_sections(sdf, P, Bv, Nv, us, zs)
    for k, g in enumerate(samples):
        r = groove.analyze_section(phi[k], us, zs, 1.0, 0.45)
        d = dict(depth=np.nan, center=np.nan, tunnel=bool(r["tunnels"]), gap=np.nan, lid=r["z_lid"])
        if r["has_open"]:
            d["depth"] = r["z_lid"] - r["z_floor"]
            d["center"] = r["u_floor"]
        else:
            d["depth"] = 0.0
        out.append((d, r))
    return out


def gap_at_depth(meas, zs_depth):
    """Gap width at the given depth below each sample's lid (0 where closed)."""
    gaps = []
    for (d, r), zd in zip(meas, zs_depth):
        if not np.isfinite(d["lid"]):
            gaps.append(np.nan)
            continue
        zt = d["lid"] - zd
        z_rows = None
        gaps.append(np.nan)
    return np.array(gaps)


def slice_mesh(V, F, p, n, e1, e2, radius):
    d = (V - p) @ n
    dT = d[F]
    cen = V[F].mean(1)
    m = (dT.min(1) < 0) & (dT.max(1) > 0) & (np.linalg.norm(cen - p, axis=1) < radius)
    T = F[m]
    dT = dT[m]
    pts = []
    for i, j in ((0, 1), (1, 2), (2, 0)):
        c = dT[:, i] * dT[:, j] < 0
        t = dT[c, i] / (dT[c, i] - dT[c, j])
        P = V[T[c, i]] + (V[T[c, j]] - V[T[c, i]]) * t[:, None]
        pts.append((np.flatnonzero(c), P))
    segs = {}
    for rows, P in pts:
        for r, q in zip(rows.tolist(), P):
            segs.setdefault(r, []).append(q)
    out = []
    for q in segs.values():
        if len(q) == 2:
            a, b = q
            out.append([[(a - p) @ e1, (a - p) @ e2], [(b - p) @ e1, (b - p) @ e2]])
    return np.array(out)


def plot_sections(path, meshes, samples, picks, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    n = len(picks)
    cols = 4
    rows = (n + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(4.2 * cols, 4.2 * rows))
    axes = np.atleast_1d(axes).ravel()
    colors = {"truth": "#2ca02c", "input": "#d62728", "result": "#1f77b4"}
    widths = {"truth": 2.5, "input": 1.2, "result": 1.4}
    for ax, i in zip(axes, picks):
        g = samples[i]
        c = g["p"] + g["up"] * g["depth"] * 0.6
        for name, (V, F) in meshes.items():
            segs = slice_mesh(V, F, c, g["along"], g["across"], g["up"], 6.0)
            if len(segs):
                ax.add_collection(LineCollection(segs, colors=colors[name], linewidths=widths[name],
                                                 label=name, alpha=0.9))
        r = max(1.6, 0.9 * g["depth"])
        ax.set_xlim(-r, r)
        ax.set_ylim(-g["depth"] * 0.6 - 0.6, g["depth"] * 0.4 + 1.2)
        ax.set_aspect("equal")
        ax.set_title("s=%.1f  %s" % (g["s"], g["state"]))
        ax.grid(alpha=0.2)
    for ax in axes[n:]:
        ax.axis("off")
    axes[0].legend(loc="lower left", fontsize=8)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=80)
    plt.close(fig)


def render(path, meshes_colors, cam, size=(1000, 760)):
    import pyvista as pv
    pv.OFF_SCREEN = True
    p = pv.Plotter(off_screen=True, window_size=size)
    for (V, F), color, opacity in meshes_colors:
        pm = pv.PolyData(V, np.hstack([np.full((len(F), 1), 3), F]).ravel())
        p.add_mesh(pm, color=color, opacity=opacity, smooth_shading=False, specular=0.25, ambient=0.15)
    p.camera_position = cam
    p.screenshot(path)
    p.close()


def exact_keys(V):
    return np.ascontiguousarray(V).view(np.dtype((np.void, 24))).ravel()


def run(model_name, outdir, depth=100, width=100, use_ref=False, seed=0, mask_states=None, tag=None,
        mask_radius=1.6, extend=1.5, model_kwargs=None, which=None, quads=False, pictures=True,
        dyna_obj=None, dyna_scale=1.0):
    t0 = time.time()
    model = MODELS[model_name](**(model_kwargs or {}))
    tag = tag or model_name
    os.makedirs(outdir, exist_ok=True)
    cache = os.path.join(outdir, "cache")
    Vg, Fg, Vd, Fd = get_meshes(model, cache, seed=seed)
    real = None
    if dyna_obj:
        # a real ZBrush DynaMesh result of the truth mesh (exported scaled down by dyna_scale)
        real = objio.read_obj(dyna_obj)
        Vd = real.V * dyna_scale
        Fd = real.triangulate()[0]
    states = mask_states or ("fused", "partial", "bridge", "bump")
    mask = models.groove_mask(Vd, model, states=states, radius=mask_radius, extend=extend, which=which)
    inp = os.path.join(outdir, tag + "_input.obj")
    if real is not None:
        mrgb = objio.mrgb_with_mask(np.full(len(Vd), b"ffffffff", dtype="S8"), mask)
        objio.write_obj(inp, Vd, (real.counts, real.idx), np.zeros(len(real.counts), np.int64), [b"Group1"], mrgb,
                        [b"# real ZBrush DynaMesh"])
    elif quads:
        q, tr = to_quads(Vd, Fd)
        polys = [np.asarray(x) for x in q] + [np.asarray(x) for x in tr.tolist()]
        mrgb = objio.mrgb_with_mask(np.full(len(Vd), b"ffffffff", dtype="S8"), mask)
        objio.write_obj(inp, Vd, polys, np.zeros(len(polys), np.int64), [b"Group1"], mrgb, [b"# quad test"])
    else:
        models.write_obj_mask(inp, Vd, Fd, mask)
    ref = ""
    if use_ref:
        ref = os.path.join(outdir, tag + "_reference.obj")
        models.write_obj_mask(ref, Vg, Fg, None)
    out = os.path.join(outdir, tag + "_result.obj")
    job = dict(**{"in": inp}, out=out, depth=depth, width=width, lang="zh", ref=ref,
               debug=os.path.join(outdir, tag + "_debug"))
    logs = []
    rep = gf_engine.run(job, log=lambda m: logs.append(str(m)))
    with open(os.path.join(outdir, tag + "_log.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(logs))
    result = dict(model=model_name, tag=tag, ok=rep.get("ok"), code=rep.get("code"),
                  engine_seconds=round(time.time() - t0, 1))
    if not rep.get("ok"):
        print(json.dumps(result, ensure_ascii=False))
        return result, rep
    R = objio.read_obj(out)
    RT, _ = R.triangulate()
    RV = R.V
    I = objio.read_obj(inp)
    IT, _ = I.triangulate()
    samples = model.groove_samples()
    # ---- openness and gaps
    op_gt = openness(Vg, Fg, samples)
    op_in = openness(Vd, Fd, samples)
    op_out = openness(RV, RT, samples)
    gap_gt = gap_at(Vg, Fg, samples)
    gap_in = gap_at(Vd, Fd, samples)
    gap_out = gap_at(RV, RT, samples)
    st = np.array([g["state"] for g in samples])
    sel_s = mask_s = np.array([True] * len(samples))
    dmg = np.isin(st, ["fused", "bridge", "partial", "bump"])
    # restrict damage metrics to samples covered by the mask
    from scipy.spatial import cKDTree
    sel_pts = Vd[mask > 0.5]
    tree = cKDTree(sel_pts)
    dsel, _ = tree.query(np.array([g["p"] + g["up"] * g["depth"] for g in samples]))
    covered = dsel < 1.0
    m_dmg = dmg & covered
    # ---- unchanged outside the mask
    keys_r = exact_keys(RV)
    order = np.argsort(keys_r)
    kr = keys_r[order]
    ki = exact_keys(I.V)
    pos = np.clip(np.searchsorted(kr, ki), 0, len(kr) - 1)
    found = kr[pos] == ki
    outside = I.mask_strength() < 0.5
    missing_outside = int((outside & ~found).sum())
    # protected faces present
    i2r = np.where(found, order[pos], -1)
    prot = ~np.any(~outside[IT], axis=1)
    rf = set(map(tuple, np.sort(RT, axis=1).tolist()))
    pt = i2r[IT[prot]]
    missing_faces = int(sum(1 for t in np.sort(pt, axis=1).tolist() if tuple(t) not in rf or min(t) < 0))
    # ---- only material removed: result vertices inside or on the input
    S_in = igl.signed_distance(RV, I.V, IT, sign_type=igl.SIGNED_DISTANCE_TYPE_PSEUDONORMAL)[0]
    added = float(S_in.max())
    # ---- checks
    b, nm, oc = meshutil.edge_check(RT)
    si = meshutil.self_intersections(RV, RT)
    si_touch = meshutil.self_intersections(RV, RT, strict=False)
    # ---- distance to truth near the damaged groove
    dmg_pts = np.array([g["p"] + g["up"] * g["depth"] * 0.5 for g, d in zip(samples, m_dmg) if d])
    def near_truth(V):
        if len(dmg_pts) == 0:
            return float("nan"), float("nan")
        dd, _ = cKDTree(dmg_pts).query(V)
        sel = dd < 1.5
        S = np.abs(igl.signed_distance(V[sel], Vg, Fg, sign_type=igl.SIGNED_DISTANCE_TYPE_PSEUDONORMAL)[0])
        return float(np.mean(S)), float(np.percentile(S, 95))
    tin = near_truth(Vd)
    tout = near_truth(RV)
    # ---- new vertices far from the groove (should be none)
    new_mask = ~np.isin(exact_keys(RV), ki)
    gpts = np.array([g["p"] + g["up"] * g["depth"] * t for g in samples for t in (0, 0.5, 1.0)])
    dnew = cKDTree(gpts).query(RV[new_mask])[0] if new_mask.any() else np.zeros(1)
    result.update(dict(
        damaged_samples=int(m_dmg.sum()),
        open_in_mean=round(float(op_in[m_dmg].mean()), 3) if m_dmg.any() else None,
        open_out_mean=round(float(op_out[m_dmg].mean()), 3) if m_dmg.any() else None,
        open_out_min=round(float(op_out[m_dmg].min()), 3) if m_dmg.any() else None,
        open_gt_mean=round(float(op_gt[m_dmg].mean()), 3) if m_dmg.any() else None,
        open_intact_out_min=round(float(op_out[~dmg].min()), 3) if (~dmg).any() else None,
        gap_in_mean=round(float(gap_in[m_dmg].mean()), 3) if m_dmg.any() else None,
        gap_out_mean=round(float(gap_out[m_dmg].mean()), 3) if m_dmg.any() else None,
        gap_gt_mean=round(float(gap_gt[m_dmg].mean()), 3) if m_dmg.any() else None,
        fused_open_frac=round(float((gap_out[m_dmg] > 0.05).mean()), 3) if m_dmg.any() else None,
        missing_outside_vertices=missing_outside, missing_protected_faces=missing_faces,
        max_added_material=round(added, 6), boundary_edges=b, nonmanifold_edges=nm, orientation_conflicts=oc,
        self_intersections=int(len(si)), touching_pairs=int(len(si_touch) - len(si)), truth_dist_in=[round(x, 4) for x in tin],
        truth_dist_out=[round(x, 4) for x in tout], new_vertex_max_dist_from_groove=round(float(dnew.max()), 3),
        flags=[(f.code, np.round(f.point, 2).tolist()) for f in rep.get("flags", [])],
        stats=rep.get("stats"), seconds=round(rep.get("seconds", 0), 2),
        vertices_in=int(len(I.V)), vertices_out=int(len(RV))))
    # per-state openness
    for s_name in ["fused", "partial", "bridge", "bump", "open"]:
        m = (st == s_name) & covered
        if m.any():
            result["open_%s" % s_name] = [round(float(op_in[m].mean()), 2), round(float(op_out[m].mean()), 2)]
            result["gap_%s" % s_name] = [round(float(gap_in[m].mean()), 2), round(float(gap_out[m].mean()), 2),
                                         round(float(gap_gt[m].mean()), 2)]
    # ---- section-based measures with the truth frames
    m_in = measure(Vd, Fd, samples)
    m_out = measure(RV, RT, samples)
    dep_in = np.array([d["depth"] for d, _ in m_in])
    dep_out = np.array([d["depth"] for d, _ in m_out])
    tun_in = np.array([d["tunnel"] for d, _ in m_in])
    tun_out = np.array([d["tunnel"] for d, _ in m_out])
    cen_out = np.array([d["center"] for d, _ in m_out])
    ref_mask = (st == "open")
    ref_depth = float(np.nanmedian(dep_in[ref_mask])) if ref_mask.any() else float("nan")
    result["ref_depth_input"] = round(ref_depth, 3)
    for s_name in ["fused", "partial", "bridge", "bump", "open"]:
        m = (st == s_name) & covered
        if m.any():
            result["depth_%s" % s_name] = [round(float(np.nanmean(dep_in[m])), 3), round(float(np.nanmean(dep_out[m])), 3),
                                           round(float(np.nanmin(dep_out[m])), 3)]
            result["tunnel_%s" % s_name] = [int(tun_in[m].sum()), int(tun_out[m].sum())]
            result["center_off_%s" % s_name] = round(float(np.nanmax(np.abs(cen_out[m]))), 3)
    # gap at the height of the lumps (0.3 of the reference depth below the rim)
    def gap_frac(meas, frac):
        out = []
        for (d, r) in meas:
            if not np.isfinite(d["lid"]):
                out.append(np.nan)
                continue
            zt = d["lid"] - frac * ref_depth
            zs_ = MEAS_ZS
            i = int(np.argmin(np.abs(zs_ - zt)))
            g = r["uR"][i] - r["uL"][i]
            out.append(float(g) if np.isfinite(g) else 0.0)
        return np.array(out)
    g3_in = gap_frac(m_in, 0.3)
    g3_out = gap_frac(m_out, 0.3)
    result["_gap30"] = dict(inp=np.round(g3_in, 3).tolist(), out=np.round(g3_out, 3).tolist())
    for s_name in ["bump", "open", "fused"]:
        m = (st == s_name) & covered
        if m.any():
            result["gap30_%s" % s_name] = [round(float(np.nanmean(g3_in[m])), 3), round(float(np.nanmean(g3_out[m])), 3),
                                           round(float(np.nanmin(g3_out[m])), 3)]
    if m_dmg.any():
        result["depth_ratio_damaged_min"] = round(float(np.nanmin(dep_out[m_dmg]) / ref_depth), 3)
        result["depth_ratio_damaged_mean"] = round(float(np.nanmean(dep_out[m_dmg]) / ref_depth), 3)
        result["tunnels_left"] = int(tun_out[m_dmg].sum())
    # bottom continuity: biggest jump of the bottom depth between neighbouring samples
    # only where the repair changed the depth (a groove's natural end is not a repair step)
    changed = np.abs(np.nan_to_num(dep_out) - np.nan_to_num(dep_in)) > 0.05
    pair = covered[1:] & covered[:-1] & (changed[1:] | changed[:-1])
    if pair.any():
        dd = np.abs(np.diff(dep_out))[pair]
        result["bottom_max_jump"] = round(float(np.nanmax(dd)), 3)
    result["_series"] = dict(s=[round(float(g["s"]), 3) for g in samples], depth_in=np.round(dep_in, 3).tolist(),
                             depth_out=np.round(dep_out, 3).tolist(), state=st.tolist(),
                             covered=covered.tolist(), center_out=np.round(cen_out, 3).tolist())
    with open(os.path.join(outdir, tag + "_metrics.json"), "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=1)
    # ---- pictures
    if not pictures:
        print(json.dumps({k: v for k, v in result.items() if not k.startswith('_')}, ensure_ascii=False))
        return result, rep
    n = len(samples)
    want = []
    for s_name in ["open", "partial", "fused", "bridge", "bump"]:
        ids = [i for i in range(n) if st[i] == s_name and covered[i]] or [i for i in range(n) if st[i] == s_name]
        if ids:
            want.extend([ids[len(ids) // 2], ids[min(len(ids) - 1, len(ids) // 4)]])
    want = sorted(set(want))[:12]
    plot_sections(os.path.join(outdir, tag + "_sections.png"),
                  {"truth": (Vg, Fg), "input": (Vd, Fd), "result": (RV, RT)}, samples, want,
                  "%s: green truth, red DynaMesh, blue repaired" % tag)
    try:
        from PIL import Image
        views = []
        # oblique views: over the middle of the damaged stretch and, if any, over a bridge or a lump
        dmg_idx = [i for i in range(n) if st[i] in ("fused", "bridge", "bump") and covered[i]]
        picks = [dmg_idx[len(dmg_idx) // 2]] if dmg_idx else [n // 2]
        for s_name in ("bridge", "bump"):
            ids = [i for i in range(n) if st[i] == s_name and covered[i]]
            if ids:
                picks.append(ids[len(ids) // 2])
                break
        for vi, i in enumerate(picks):
            g = samples[i]
            top = g["p"] + g["up"] * g["depth"]
            eye = top + g["up"] * 5.5 + g["across"] * 2.2 + g["along"] * 4.5
            cam = [tuple(eye), tuple(top - g["up"] * 0.4), tuple(g["up"])]
            a = os.path.join(outdir, "%s_in_v%d.png" % (tag, vi))
            b = os.path.join(outdir, "%s_out_v%d.png" % (tag, vi))
            render(a, [((Vd, Fd), "#d9d0c7", 1.0)], cam, size=(760, 560))
            render(b, [((RV, RT), "#d9d0c7", 1.0)], cam, size=(760, 560))
            views.append((a, b))
        W = Image.new("RGB", (1520, 560 * len(views)), "white")
        for vi, (a, b) in enumerate(views):
            W.paste(Image.open(a), (0, 560 * vi))
            W.paste(Image.open(b), (760, 560 * vi))
        W.save(os.path.join(outdir, tag + "_3d.png"))
    except Exception as exc:
        print("render failed:", exc)
    print(json.dumps({k: v for k, v in result.items() if not k.startswith('_')}, ensure_ascii=False))
    return result, rep


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("model")
    ap.add_argument("outdir")
    ap.add_argument("--depth", type=float, default=100)
    ap.add_argument("--width", type=float, default=100)
    ap.add_argument("--ref", action="store_true")
    ap.add_argument("--tag", default=None)
    a = ap.parse_args()
    run(a.model, a.outdir, a.depth, a.width, a.ref, tag=a.tag)
