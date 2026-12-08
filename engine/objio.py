"""OBJ input/output for ZBrush exports.

ZBrush writes: a few comment lines, one ``v x y z`` line per vertex, an
optional ``#MRGB`` block (one MMRRGGBB hex value per vertex: MM = mask with
ff = unmasked / 00 = fully masked, then the polypaint colour), then the faces
(``f a b c [d]``, 1-based) in runs that start with ``g <group>`` lines.

The reader keeps the byte ranges of the original vertex and face lines so the
writer can copy untouched lines verbatim (fast for multi-million-face meshes
and bit-exact for the geometry the tool must not change).
"""
import numpy as np

MRGB_HEADER = (b"# The following MRGB block contains ZBrush Vertex Color (Polypaint) and masking output "
               b"as 4 hexadecimal values per vertex. The vertex color format is MMRRGGBB with up to 64 "
               b"entries per MRGB line.")
MRGB_FOOTER = b"# End of MRGB block "


class ObjError(Exception):
    pass


class ObjMesh:
    """Polygon mesh as read from an OBJ file.

    V        (n,3) float64 vertex positions
    counts   (m,)  vertices per face
    offsets  (m+1,) start of each face in ``idx``
    idx      (sum counts,) 0-based vertex indices
    face_group (m,) index into ``group_names`` (-1 = no group)
    mrgb     (n,) dtype S8 values or None
    """

    def __init__(self, V, counts, idx, face_group=None, group_names=None, mrgb=None,
                 header=None, raw=None, v_span=None, f_span=None, had_uv=False):
        self.V = np.ascontiguousarray(V, dtype=np.float64)
        self.counts = np.asarray(counts, dtype=np.int64)
        self.idx = np.asarray(idx, dtype=np.int64)
        self.offsets = np.zeros(len(self.counts) + 1, dtype=np.int64)
        np.cumsum(self.counts, out=self.offsets[1:])
        m = len(self.counts)
        self.face_group = (np.full(m, -1, dtype=np.int32) if face_group is None
                           else np.asarray(face_group, dtype=np.int32))
        self.group_names = list(group_names or [])
        self.mrgb = mrgb
        self.header = header or []
        self.raw = raw          # original file bytes (for verbatim copies)
        self.v_span = v_span    # (n,2) byte ranges of the vertex lines in raw
        self.f_span = f_span    # (m,2) byte ranges of the face lines in raw
        self.had_uv = had_uv

    @property
    def n_vertices(self):
        return len(self.V)

    @property
    def n_faces(self):
        return len(self.counts)

    def face(self, i):
        return self.idx[self.offsets[i]:self.offsets[i + 1]]

    def triangulate(self):
        """Fan triangulation. Returns (F (k,3) int64, tri_face (k,) owning polygon)."""
        counts, offs, idx = self.counts, self.offsets, self.idx
        if len(counts) == 0:
            return np.zeros((0, 3), np.int64), np.zeros(0, np.int64)
        ntri = counts - 2
        if (ntri < 1).any():
            raise ObjError("face with fewer than 3 vertices")
        tri_face = np.repeat(np.arange(len(counts)), ntri)
        # corner k of the fan for triangle j of face f: (0, j+1, j+2)
        first = np.repeat(offs[:-1], ntri)
        local = np.arange(len(tri_face)) - np.repeat(np.cumsum(ntri) - ntri, ntri)
        F = np.stack([idx[first], idx[first + local + 1], idx[first + local + 2]], axis=1)
        return F, tri_face

    def mask_strength(self):
        """Per-vertex mask in [0,1] (1 = fully masked) or None without an #MRGB block."""
        if self.mrgb is None:
            return None
        mm = np.frombuffer(self.mrgb.tobytes(), dtype=np.uint8).reshape(-1, 8)[:, :2]
        hexv = _hex_pair(mm)
        return 1.0 - hexv / 255.0


_HEXVAL = np.full(256, -1, dtype=np.int16)
for _i, _c in enumerate(b"0123456789abcdef"):
    _HEXVAL[_c] = _i
for _i, _c in enumerate(b"ABCDEF"):
    _HEXVAL[_c] = 10 + _i


def _hex_pair(two_cols):
    hi = _HEXVAL[two_cols[:, 0]]
    lo = _HEXVAL[two_cols[:, 1]]
    if (hi < 0).any() or (lo < 0).any():
        raise ObjError("bad hexadecimal value in the #MRGB block")
    return (hi * 16 + lo).astype(np.float64)


def _parse_floats(chunk, expect):
    vals = np.array(chunk.split(), dtype=np.float64) if chunk else np.zeros(0)
    if vals.size != expect:
        raise ObjError("vertex lines do not hold exactly three numbers")
    return vals


def read_obj(path):
    with open(path, "rb") as fh:
        data = fh.read()
    if not data.endswith(b"\n"):
        data += b"\n"
    buf = np.frombuffer(data, dtype=np.uint8)
    nl = np.flatnonzero(buf == 10)
    starts = np.empty(len(nl), dtype=np.int64)
    starts[0] = 0
    starts[1:] = nl[:-1] + 1
    ends = nl.copy()
    # strip \r
    cr = (ends > starts) & (buf[np.maximum(ends - 1, 0)] == 13)
    ends[cr] -= 1
    # skip leading blanks
    lead = buf[np.minimum(starts, len(buf) - 1)]
    for _ in range(4):
        sp = ((lead == 32) | (lead == 9)) & (starts < ends)
        if not sp.any():
            break
        starts[sp] += 1
        lead = buf[np.minimum(starts, len(buf) - 1)]
    c0 = buf[np.minimum(starts, len(buf) - 1)]
    c1 = buf[np.minimum(starts + 1, len(buf) - 1)]
    nonempty = ends > starts
    ws1 = (c1 == 32) | (c1 == 9)
    is_v = nonempty & (c0 == ord("v")) & ws1
    is_vt = nonempty & (c0 == ord("v")) & (c1 == ord("t"))
    is_f = nonempty & (c0 == ord("f")) & ws1
    is_g = nonempty & (c0 == ord("g")) & (ws1 | (ends == starts + 1))
    is_hash = nonempty & (c0 == ord("#"))
    is_mrgb = np.zeros_like(is_hash)
    for i in np.flatnonzero(is_hash & (c1 == ord("M"))):
        if data[starts[i]:starts[i] + 5] == b"#MRGB":
            is_mrgb[i] = True

    vl = np.flatnonzero(is_v)
    fl = np.flatnonzero(is_f)
    if len(vl) == 0 or len(fl) == 0:
        raise ObjError("the OBJ file has no vertices or no faces")
    first_v = vl[0]
    header = [data[starts[i]:ends[i]] for i in range(first_v) if is_hash[i] and not is_mrgb[i]]

    # vertices: x y z after 'v'
    v_span = np.stack([starts[vl], ends[vl]], axis=1)
    contiguous = (vl[-1] - vl[0] + 1) == len(vl)
    if contiguous:
        chunk = data[starts[vl[0]]:ends[vl[-1]]]
    else:
        chunk = b"\n".join(data[s:e] for s, e in v_span)
    chunk = chunk.replace(b"v", b" ")
    try:
        V = _parse_floats(chunk, 3 * len(vl)).reshape(-1, 3)
    except (ObjError, ValueError):
        rows = []
        for s, e in v_span:
            parts = data[s:e].split()
            if len(parts) < 4:
                raise ObjError("short vertex line")
            rows.append([float(parts[1]), float(parts[2]), float(parts[3])])
        V = np.asarray(rows, dtype=np.float64)

    # faces
    f_span = np.stack([starts[fl], ends[fl]], axis=1)
    contiguous_f = (fl[-1] - fl[0] + 1) == len(fl)
    if contiguous_f:
        fchunk = data[starts[fl[0]]:ends[fl[-1]]]
    else:
        fchunk = b"\n".join(data[s:e] for s, e in f_span)
    had_uv = b"/" in fchunk
    toks = np.array(fchunk.split())
    is_mark = toks == b"f"
    nface_marks = int(is_mark.sum())
    if nface_marks != len(fl):
        # 'g' or other lines inside the face chunk: fall back to per line
        counts, flat = [], []
        for s, e in f_span:
            parts = data[s:e].split()[1:]
            counts.append(len(parts))
            flat.extend(int(p.split(b"/")[0]) for p in parts)
        counts = np.asarray(counts, np.int64)
        idx = np.asarray(flat, np.int64)
    else:
        pos = np.flatnonzero(is_mark)
        counts = np.diff(np.append(pos, len(toks))) - 1
        vals = toks[~is_mark]
        if had_uv:
            vals = np.char.partition(vals, b"/")[:, 0]
        idx = vals.astype(np.int64)
    nv = len(V)
    neg = idx < 0
    if neg.any():
        # relative indices: resolve against the vertices read so far (approximate: total)
        idx[neg] = nv + idx[neg] + 1
    idx = idx - 1
    if len(idx) and (idx.min() < 0 or idx.max() >= nv):
        raise ObjError("face index out of range")
    if (counts < 3).any():
        raise ObjError("face with fewer than three vertices")

    # groups
    gl = np.flatnonzero(is_g)
    group_names = []
    face_group = np.full(len(fl), -1, dtype=np.int32)
    if len(gl):
        name_id = {}
        gid = np.empty(len(gl), dtype=np.int32)
        for k, i in enumerate(gl):
            nm = data[starts[i] + 1:ends[i]].strip()
            if nm not in name_id:
                name_id[nm] = len(group_names)
                group_names.append(nm)
            gid[k] = name_id[nm]
        which = np.searchsorted(gl, fl) - 1
        ok = which >= 0
        face_group[ok] = gid[which[ok]]

    # MRGB
    mrgb = None
    ml = np.flatnonzero(is_mrgb)
    if len(ml):
        payload = b"".join(data[starts[i] + 5:ends[i]].strip() for i in ml)
        if len(payload) % 8 == 0 and len(payload) // 8 == nv:
            mrgb = np.frombuffer(payload, dtype="S8").copy()
            # validate hex
            _hex_pair(np.frombuffer(payload, dtype=np.uint8).reshape(-1, 8)[:, :2])
        else:
            raise ObjError("the #MRGB block does not match the vertex count (%d values, %d vertices)"
                           % (len(payload) // 8, nv))

    return ObjMesh(V, counts, idx, face_group, group_names, mrgb, header, data,
                   v_span, f_span, had_uv)


def _fmt_vertices(V):
    return b"\n".join(("v %.8g %.8g %.8g" % (x, y, z)).encode() for x, y, z in V.tolist())


def _fmt_faces(counts, offsets, idx1):
    out = []
    lst = idx1.tolist()
    for c, o in zip(counts.tolist(), offsets[:-1].tolist()):
        out.append("f " + " ".join(map(str, lst[o:o + c])))
    return "\n".join(out).encode()


def write_obj(path, V, polys, poly_group, group_names, mrgb=None, header=None,
              src=None, vert_src=None, poly_src=None):
    """Write an OBJ.

    V           (n,3) positions
    polys       list of int arrays (0-based) or (counts, idx) tuple
    poly_group  (m,) group index per polygon (-1 = none)
    mrgb        (n,) S8 values or None
    src         source ObjMesh for verbatim copies (optional)
    vert_src    (n,) index of the source vertex whose line can be copied verbatim (-1 = format)
    poly_src    (m,) index of the source face whose line can be copied verbatim (-1 = format);
                only valid when that face's vertex indices are unchanged.
    """
    n = len(V)
    if isinstance(polys, tuple):
        counts, idx = polys
        counts = np.asarray(counts, np.int64)
        idx = np.asarray(idx, np.int64)
    else:
        counts = np.array([len(p) for p in polys], np.int64)
        idx = np.concatenate([np.asarray(p, np.int64) for p in polys]) if len(polys) else np.zeros(0, np.int64)
    m = len(counts)
    offsets = np.zeros(m + 1, np.int64)
    np.cumsum(counts, out=offsets[1:])
    poly_group = np.asarray(poly_group, np.int64) if poly_group is not None else np.full(m, -1)

    parts = []
    hdr = [h for h in (header or []) if not h.startswith(b"#Vertex Count") and not h.startswith(b"#Face Count")]
    if hdr and hdr[0].startswith(b"# File exported by ZBrush"):
        parts.extend(hdr[:2])
        hdr = hdr[2:]
    else:
        parts.append(b"# GrooveFix result")
    parts.append(b"#Vertex Count %d" % n)
    parts.append(b"#Face Count %d" % m)
    parts.extend(hdr)

    # vertices
    if src is not None and vert_src is not None and src.raw is not None:
        vert_src = np.asarray(vert_src, np.int64)
        raw = src.raw
        span = src.v_span
        lines = [None] * n
        copy = np.flatnonzero(vert_src >= 0)
        for i, s in zip(copy.tolist(), vert_src[copy].tolist()):
            a, b = span[s]
            lines[i] = raw[a:b]
        fmt = np.flatnonzero(vert_src < 0)
        if len(fmt):
            new = _fmt_vertices(V[fmt]).split(b"\n")
            for i, l in zip(fmt.tolist(), new):
                lines[i] = l
        parts.append(b"\n".join(lines))
    else:
        parts.append(_fmt_vertices(V))

    if mrgb is not None:
        vals = np.asarray(mrgb, dtype="S8")
        parts.append(MRGB_HEADER)
        blob = vals.tobytes()
        step = 64 * 8
        parts.append(b"\n".join(b"#MRGB " + blob[i:i + step] for i in range(0, len(blob), step)))
        parts.append(MRGB_FOOTER)

    # faces, grouped: keep runs per group
    order = np.argsort(poly_group, kind="stable")
    g_sorted = poly_group[order]
    run_starts = np.flatnonzero(np.r_[True, g_sorted[1:] != g_sorted[:-1]])
    run_ends = np.r_[run_starts[1:], len(order)]
    idx1 = idx + 1
    use_src = src is not None and poly_src is not None and src.raw is not None and not src.had_uv
    if use_src:
        poly_src = np.asarray(poly_src, np.int64)
    for rs, re_ in zip(run_starts.tolist(), run_ends.tolist()):
        g = int(g_sorted[rs])
        if g >= 0:
            parts.append(b"g " + group_names[g])
        sel = order[rs:re_]
        if use_src:
            lines = [None] * len(sel)
            ps = poly_src[sel]
            fmt_local = np.flatnonzero(ps < 0)
            cp_local = np.flatnonzero(ps >= 0)
            raw, span = src.raw, src.f_span
            for j, s in zip(cp_local.tolist(), ps[cp_local].tolist()):
                a, b = span[s]
                lines[j] = raw[a:b]
            if len(fmt_local):
                fs = sel[fmt_local]
                c = counts[fs]
                o = np.zeros(len(fs) + 1, np.int64)
                np.cumsum(c, out=o[1:])
                flat = np.concatenate([idx1[offsets[f]:offsets[f + 1]] for f in fs.tolist()])
                txt = _fmt_faces(c, o, flat).split(b"\n")
                for j, l in zip(fmt_local.tolist(), txt):
                    lines[j] = l
            parts.append(b"\n".join(lines))
        else:
            c = counts[sel]
            o = np.zeros(len(sel) + 1, np.int64)
            np.cumsum(c, out=o[1:])
            flat = (np.concatenate([idx1[offsets[f]:offsets[f + 1]] for f in sel.tolist()])
                    if len(sel) else np.zeros(0, np.int64))
            parts.append(_fmt_faces(c, o, flat))
    data = b"\n".join(parts) + b"\n"
    tmp = str(path) + ".part"
    with open(tmp, "wb") as fh:
        fh.write(data)
    import os
    os.replace(tmp, path)


def mrgb_with_mask(values, mask01):
    """Replace the MM byte of S8 MRGB values with a mask strength in [0,1] (1 = masked)."""
    vals = np.frombuffer(np.asarray(values, dtype="S8").tobytes(), dtype=np.uint8).reshape(-1, 8).copy()
    mm = np.clip(np.round((1.0 - np.asarray(mask01, np.float64)) * 255), 0, 255).astype(np.int64)
    hexd = np.frombuffer(b"0123456789abcdef", dtype=np.uint8)
    vals[:, 0] = hexd[mm // 16]
    vals[:, 1] = hexd[mm % 16]
    return np.frombuffer(vals.tobytes(), dtype="S8").copy()
