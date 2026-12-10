"""GrooveFix engine: repairs grooves that DynaMesh fused, inside the masked area.

Usage (as the ZBrush plugin runs it):  GrooveFixEngine.exe  [job.txt]
The job file holds key=value lines:
    in=<OBJ exported from ZBrush>       out=<result OBJ>
    report=<report file>                 progress=<progress file>
    depth=100   width=100   lang=zh|en|ja   ref=<reference OBJ or empty>
Report: first line "GF_OK <code>" or "GF_ERR <code>", then message lines (UTF-8, LF).
"""
import os
import sys
import time
import traceback

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import objio  # noqa: E402
import meshutil  # noqa: E402
import groove  # noqa: E402
import carve  # noqa: E402
from sdf import LocalSDF, WindingSDF  # noqa: E402

VERSION = "1.0.2"

MSG = {
    "NOMASK": ("没有找到遮罩。请先用遮罩（按住 Ctrl 涂）把受损的那段沟盖住，两端各多盖一点完好的沟。",
               "No mask found. Mask the damaged stretch of the groove first (Ctrl + paint), including a bit of intact groove at both ends.",
               "マスクがありません。損傷した溝を Ctrl＋ペイントでマスクし、両端の無傷の溝も少し含めてください。"),
    "FULLMASK": ("整个模型几乎都被遮住了。请只遮住要修的那段沟。",
                 "Almost the whole model is masked. Mask only the stretch of groove to repair.",
                 "モデルのほぼ全体がマスクされています。修復する溝の区間だけをマスクしてください。"),
    "NOREF": ("遮罩范围里和两端都没找到完好的沟形，无法推算。请把遮罩沿沟往两端延长到完好的地方。",
              "No intact groove found in or next to the mask. Extend the mask along the groove to where it is still intact.",
              "マスク内と両端に無傷の溝が見つからず推定できません。マスクを溝に沿って無傷の所まで延ばしてください。"),
    "NOGROOVE": ("遮罩范围里没有找到沟。请沿着沟的走向涂一条带状遮罩。",
                 "No groove found under the mask. Paint the mask as a strip along the groove.",
                 "マスク内に溝が見つかりません。溝に沿って帯状にマスクを描いてください。"),
    "NOTMANIFOLD": ("模型不是封闭的流形网格（有破洞或非流形边），无法安全地刻沟。请先用 DynaMesh 或 Close Holes 修好。",
                    "The mesh is not closed/manifold (holes or non-manifold edges). Fix it first (DynaMesh or Close Holes).",
                    "メッシュが閉じた多様体ではありません（穴や非多様体エッジ）。先に DynaMesh か Close Holes で直してください。"),
    "NOCHANGE": ("分析完了，但没有需要刻开的地方（沟已经是通的）。",
                 "Analysed, but there was nothing to carve (the groove is already open).",
                 "解析しましたが、彫る所はありません（溝はすでに開いています）。"),
    "SUBDIV": ("", "", ""),
    "READ": ("读不了导出的模型文件。", "Could not read the exported model.", "書き出したモデルファイルを読めません。"),
    "CRASH": ("计算程序出错了（已自动重试）。请再点一次「修复预览」；详细记录在 C:\\ZGroove\\report_log.txt。",
              "The engine failed (retried automatically). Click Preview Repair again; details: C:\\ZGroove\\report_log.txt.",
              "計算プログラムでエラー（自動再試行済み）。もう一度「修復プレビュー」を押してください。詳細：C:\\ZGroove\\report_log.txt"),
}


def read_job(path):
    job = {}
    with open(path, "rb") as fh:
        for raw in fh.read().decode("utf-8", "replace").splitlines():
            if "=" in raw:
                k, v = raw.split("=", 1)
                job[k.strip().lower()] = v.strip()
    return job


class Progress:
    def __init__(self, path):
        self.path = path
        self.t0 = time.time()

    def __call__(self, frac, text=""):
        if not self.path:
            return
        try:
            tmp = self.path + ".part"
            with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
                fh.write("%d%%  %s\n" % (int(round(100 * frac)), text))
            os.replace(tmp, self.path)
        except OSError:
            pass


def run(job, log=print):
    """Run a job dict. Returns a report dict (also used by the tests)."""
    t0 = time.time()
    lang = _lang(job)
    prog = Progress(job.get("progress"))
    say = lambda a, b, c="": {"zh": a, "ja": c or b}.get(lang, b)
    prog(0.02, say("读取模型", "reading", "モデル読込"))
    for key in ("out", "backup"):
        if job.get(key):
            os.makedirs(os.path.dirname(os.path.abspath(job[key])), exist_ok=True)
    if job.get("backup"):
        import shutil
        shutil.copyfile(job["in"], job["backup"])
    obj = objio.read_obj(job["in"])
    log("read %s: %d vertices, %d faces (%.1fs)" % (job["in"], obj.n_vertices, obj.n_faces, time.time() - t0))
    mask = obj.mask_strength()
    if mask is None:
        return dict(ok=False, code="NOMASK")
    sel = mask >= 0.5
    if sel.sum() < 8:
        return dict(ok=False, code="NOMASK")
    if sel.mean() > 0.6:
        return dict(ok=False, code="FULLMASK")
    F, tri_face = obj.triangulate()
    V = obj.V
    # inside-out meshes (normals pointing in): work on a flipped copy, flip new faces back
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    inside_out = float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum()) < 0
    if inside_out:
        F = F[:, ::-1].copy()
        log("mesh is inside-out; processing a flipped copy")
    # protected triangles: every vertex of the owning polygon unmasked
    poly_sel_any = np.zeros(obj.n_faces, bool)
    np.logical_or.at(poly_sel_any, np.repeat(np.arange(obj.n_faces), obj.counts), sel[obj.idx])
    prot_tri = ~poly_sel_any[tri_face]
    # typical edge length in the masked area
    PE = meshutil.poly_edges(obj.counts, obj.offsets, obj.idx)
    PEs = PE[sel[PE[:, 0]] | sel[PE[:, 1]]]
    h = float(np.median(np.linalg.norm(V[PEs[:, 0]] - V[PEs[:, 1]], axis=1)))
    ctx = type("Ctx", (), {})()
    ctx.V = V
    ctx.F = F
    ctx.h = h
    # restrict the graph work to a neighbourhood of the selection
    ctx.E = PE
    prog(0.08, say("准备网格", "preparing", "メッシュ準備"))
    ctx.vn = meshutil.vertex_normals(V, F)
    ctx.va = meshutil.vertex_areas(V, F)
    comp, ncomp = meshutil.components(len(V), PE, sel)
    params = groove.Params(depth_pct=float(job.get("depth", 100)), width_pct=float(job.get("width", 100)),
                           debug_dir=job.get("debug") or None)
    ref = job.get("ref") or ""
    ref_mesh = None
    if ref and os.path.isfile(ref):
        try:
            robj = objio.read_obj(ref)
            RF, _ = robj.triangulate()
            ref_mesh = (robj.V, RF)
            log("reference: %d vertices" % robj.n_vertices)
        except Exception as exc:
            log("reference unreadable: %s" % exc)
    segs = []
    flags = []
    errors = []
    volumes = []
    for ci in range(ncomp):
        S = comp == ci
        if S.sum() < 12:
            continue
        prog(0.12 + 0.5 * ci / max(ncomp, 1), say("分析沟形", "analysing", "溝形を解析"))
        lo = V[S].min(0)
        hi = V[S].max(0)
        diag = float(np.linalg.norm(hi - lo))
        margin = 2.5 * diag + 20 * h
        if ref_mesh is not None:
            sdf = WindingSDF(ref_mesh[0], ref_mesh[1], lo, hi, margin)
        else:
            sdf = LocalSDF(V, F, lo, hi, margin)
        seg = groove.analyze_segment(ctx, S, params, sdf, seg_id=ci, log=log,
                                     reference=ref_mesh is not None)
        if not seg.ok:
            errors.append((seg.error, getattr(seg, "where", V[S].mean(0))))
            log("segment %d: %s" % (ci, seg.error))
            continue
        segs.append(seg)
        flags.extend(seg.flags)
        log("segment %d: %s" % (ci, seg.stats))
        log("segment %d states: %s" % (ci, "".join("GFBbOX"[int(x)] for x in seg.state)))
        K, fl = carve.build_volume(seg, V, F, prot_tri, log=log)
        flags.extend(fl)
        if K is not None:
            volumes.append(K)
    if not volumes:
        if errors:
            code = errors[0][0]
            return dict(ok=False, code=code, where=[e[1].tolist() for e in errors])
        return dict(ok=False, code="NOCHANGE", segments=[s.stats for s in segs])
    prog(0.7, say("刻沟", "carving", "溝を彫る"))
    try:
        res = carve.carve_mesh(obj, F, tri_face, volumes, log=log, flip_new=inside_out)
    except RuntimeError as exc:
        if "NOTMANIFOLD" in str(exc):
            return dict(ok=False, code="NOTMANIFOLD")
        raise
    if not res.changed:
        return dict(ok=False, code="NOCHANGE", segments=[s.stats for s in segs])
    prog(0.85, say("检查结果", "checking", "結果を検査"))
    # checks on the result
    TT = _triangulate(res.counts, res.idx)
    b, nm, oc = meshutil.edge_check(TT)
    newt = np.flatnonzero(np.repeat(res.poly_src < 0, res.counts - 2))
    near = _near_faces(res.V, TT, newt, 2.0 * h)
    si = meshutil.self_intersections(res.V, TT, faces=newt, others=near)
    # marks: changed area lightly, places to check fully
    mark = np.where(res.changed_v, 0.3, 0.0)
    if flags:
        from scipy.spatial import cKDTree
        tree = cKDTree(res.V)
        for fl in flags:
            for i in tree.query_ball_point(fl.point, 1.2 * h + 0.25 * max(s.W for s in segs)):
                mark[i] = 1.0
    if si.size:
        for t in np.unique(si.ravel()):
            mark[TT[t]] = 1.0
    mrgb = None
    if obj.mrgb is not None:
        base = np.empty(len(res.V), dtype="S8")
        src = res.vert_src
        has = src >= 0
        base[has] = obj.mrgb[src[has]]
        if (~has).any():
            from scipy.spatial import cKDTree
            _, nn = cKDTree(V).query(res.V[~has])
            base[~has] = obj.mrgb[nn]
        mrgb = objio.mrgb_with_mask(base, mark)
    prog(0.9, say("写出结果", "writing", "結果を書出し"))
    out = job["out"]
    objio.write_obj(out, res.V, (res.counts, res.idx), res.poly_group, obj.group_names, mrgb, obj.header,
                    src=obj, vert_src=res.vert_src, poly_src=res.poly_src)
    prog(1.0, say("完成", "done", "完了"))
    st = dict(filled=sum(s.stats["runs_filled"] for s in segs), bridge=sum(s.stats["runs_bridge"] for s in segs),
              bump=sum(s.stats["runs_bump"] for s in segs))
    rep = dict(ok=True, code="OK", seconds=time.time() - t0, vertices=int(len(res.V)),
               faces=int(len(res.counts)), new_vertices=int(res.n_new_vertices),
               removed_vertices=int(res.n_dead_vertices), polys_modified=int(res.polys_modified),
               polys_removed=int(res.polys_removed), boundary_edges=b, nonmanifold_edges=nm,
               orientation_conflicts=oc, self_intersections=int(len(si)), flags=flags,
               segments=[s.stats for s in segs], stats=st, removed_volume=res.removed_volume,
               errors=errors)
    return rep


def _triangulate(counts, idx):
    offs = np.zeros(len(counts) + 1, np.int64)
    np.cumsum(counts, out=offs[1:])
    ntri = counts - 2
    first = np.repeat(offs[:-1], ntri)
    local = np.arange(int(ntri.sum())) - np.repeat(np.cumsum(ntri) - ntri, ntri)
    return np.stack([idx[first], idx[first + local + 1], idx[first + local + 2]], axis=1)


def _near_faces(V, T, faces, r):
    if len(faces) == 0:
        return faces
    c = V[T].mean(1)
    lo = c[faces].min(0) - r
    hi = c[faces].max(0) + r
    return np.flatnonzero(np.all((c >= lo) & (c <= hi), axis=1))


def _fit(text, limit=240):
    """Cut a message to at most `limit` UTF-8 bytes (ZScript strings stop at 255)."""
    b = text.encode("utf-8")
    if len(b) <= limit:
        return text
    return b[:limit].decode("utf-8", "ignore")


LANGS = ("zh", "en", "ja")


def _lang(job_or_lang):
    """'zh' / 'en' / 'ja' from a job dict, a language string or the old zh bool."""
    if isinstance(job_or_lang, dict):
        job_or_lang = job_or_lang.get("lang", "zh")
    if job_or_lang is True:
        return "zh"
    if job_or_lang is False:
        return "en"
    return job_or_lang if job_or_lang in LANGS else "zh"


def _msg(code, lang):
    t = MSG.get(code, MSG["CRASH"])
    return t[LANGS.index(lang)] or t[1]


def message_lines(rep, zh=True):
    """Up to five lines for the ZBrush note (each < 240 bytes); the plugin adds the closing hint.
    zh: language 'zh' / 'en' / 'ja' (True / False still mean zh / en)."""
    lang = _lang(zh)
    L = []
    if not rep.get("ok"):
        code = rep.get("code", "CRASH")
        L.append(_msg(code, lang) or code)
        return [_fit(x) for x in L]
    st = rep["stats"]
    parts = []
    if lang == "ja":
        if st["filled"]:
            parts.append("埋まった溝 %d 区間" % st["filled"])
        if st["bridge"]:
            parts.append("くっついた橋 %d か所" % st["bridge"])
        if st["bump"]:
            parts.append("突起 %d か所" % st["bump"])
        L.append("溝を修復しました：" + ("、".join(parts) if parts else "両端に合わせて溝形を整えました") + "。変更部分は薄くマスクしています。")
    elif lang == "zh":
        if st["filled"]:
            parts.append("填平的沟 %d 段" % st["filled"])
        if st["bridge"]:
            parts.append("粘连的桥 %d 处" % st["bridge"])
        if st["bump"]:
            parts.append("凸粒 %d 处" % st["bump"])
        L.append("沟槽已修复：" + ("、".join(parts) if parts else "沟形已按两端修整") + "。改动处已淡淡遮住。")
    else:
        if st["filled"]:
            parts.append("%d filled stretch(es)" % st["filled"])
        if st["bridge"]:
            parts.append("%d bridge(s)" % st["bridge"])
        if st["bump"]:
            parts.append("%d lump(s)" % st["bump"])
        L.append("Groove repaired: " + (", ".join(parts) if parts else "reshaped after the intact ends") +
                 ". The changed area is lightly masked.")
    fl = rep.get("flags") or []
    if fl:
        L.append({"zh": "有 %d 处需要人工确认，已用深色遮罩标出：",
                  "ja": "%d か所は手動で確認してください（濃いマスクで表示）："}.get(
                      lang, "%d place(s) need a manual check (dark mask):") % len(fl))
        seen = []
        for f in fl:
            t = f.text(lang)
            if t not in seen:
                seen.append(t)
        for t in seen[:2]:
            L.append("- " + t)
    bad = (rep.get("self_intersections") or 0) + (rep.get("boundary_edges") or 0) + (rep.get("nonmanifold_edges") or 0)
    if bad:
        L.append({"zh": "注意：检查发现 %d 处自交或破面，已用深色遮罩标出。",
                  "ja": "注意：自己交差か穴が %d か所あり、濃いマスクで表示しています。"}.get(
                      lang, "Note: %d self-intersection(s) or open edge(s) found; they are masked dark.") % bad)
    return [_fit(x) for x in L[:5]]


def _no_crash_dialog():
    """A native crash ends the process at once (no Windows Error Reporting window that
    keeps it suspended while ZBrush waits for the report)."""
    if os.name == "nt":
        try:
            import ctypes
            # SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX | SEM_NOOPENFILEERRORBOX
            ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002 | 0x8000)
        except Exception:
            pass


def _paths(argv):
    base = os.path.dirname(os.path.abspath(sys.executable if getattr(sys, "frozen", False) else __file__))
    args = [a for a in argv[1:] if a != "--worker"]
    job_path = args[0] if args else os.path.join(os.path.dirname(base), "job.txt")
    if not os.path.isfile(job_path):
        job_path = os.path.join(base, "job.txt")
    job = read_job(job_path)
    report_path = job.get("report") or os.path.join(os.path.dirname(job_path), "report.txt")
    return job_path, job, report_path


def _write_report(report_path, head, lines):
    lines = (list(lines) + [""] * 5)[:5]
    tmp = report_path + ".part"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(head + "\n")
        for l in lines:
            fh.write(l.replace("\n", " ") + "\n")
    os.replace(tmp, report_path)


def supervise(argv, tries=3):
    """Run the repair in a worker process. A native crash of the worker (seen now and then
    in the test VM, never on the build machine) gets another try; after `tries` crashes a
    GF_ERR CRASH report is written right away, so the plugin does not wait for its time-out.
    Each crash's log (with the faulthandler stack) is appended to crash_log.txt."""
    import subprocess
    _no_crash_dialog()
    job_path, job, report_path = _paths(argv)
    if getattr(sys, "frozen", False):
        cmd = [sys.executable, job_path, "--worker"]
    else:
        cmd = [sys.executable, os.path.abspath(__file__), job_path, "--worker"]
    flags = 0x08000000 if os.name == "nt" else 0       # CREATE_NO_WINDOW
    log_path = os.path.splitext(report_path)[0] + "_log.txt"
    for f in (report_path, log_path):
        if os.path.exists(f):
            os.remove(f)
    rc = None
    crash_path = os.path.join(os.path.dirname(report_path), "crash_log.txt")
    for k in range(tries):
        rc = subprocess.call(cmd, creationflags=flags)
        if os.path.exists(report_path):
            return rc
        try:
            text = open(log_path, encoding="utf-8", errors="replace").read() if os.path.exists(log_path) else ""
            with open(crash_path, "a", encoding="utf-8", newline="\n") as fh:
                fh.write("==== %s  try %d  exit code %s\n%s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), k + 1, rc,
                                                                text[-6000:]))
            os.remove(log_path)
        except OSError:
            pass
    try:
        with open(log_path, "a", encoding="utf-8", newline="\n") as fh:
            fh.write("worker exit code %s without a report (%d tries)\n" % (rc, tries))
    except OSError:
        pass
    _write_report(report_path, "GF_ERR CRASH", [_msg("CRASH", _lang(job))])
    return 1


def main(argv):
    if "--worker" not in argv:
        return supervise(argv)
    _no_crash_dialog()
    job_path, job, report_path = _paths(argv)
    log_path = os.path.splitext(report_path)[0] + "_log.txt"
    logf = open(log_path, "a", encoding="utf-8", newline="\n")    # the supervisor clears it
    try:
        import faulthandler
        faulthandler.enable(file=logf)      # native crash: Python stack goes into the log
    except Exception:
        pass
    if os.environ.get("GF_TEST_CRASH") == "1":     # test hook: a real native crash (SIGSEGV)
        faulthandler._sigsegv()

    def log(msg):
        logf.write(str(msg) + "\n")
        logf.flush()

    log("GrooveFix %s  %s" % (VERSION, time.strftime("%Y-%m-%d %H:%M:%S")))
    log("job: %s" % job)
    zh = _lang(job)
    try:
        rep = run(job, log=log)
    except Exception:
        tb = traceback.format_exc()
        log(tb)
        rep = dict(ok=False, code="CRASH")
        try:
            with open(os.path.join(os.path.dirname(report_path), "crash_log.txt"), "a", encoding="utf-8",
                      newline="\n") as fh:
                fh.write("==== %s  python exception\n%s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), tb))
        except OSError:
            pass
    lines = message_lines(rep, zh)
    head = ("GF_OK %s" % rep.get("code", "OK")) if rep.get("ok") else ("GF_ERR %s" % rep.get("code", "CRASH"))
    log("report: %s" % {k: v for k, v in rep.items() if k != "flags"})
    for f in rep.get("flags") or []:
        log("flag %s at %s" % (f.code, np.round(f.point, 5).tolist()))
    _write_report(report_path, head, lines)
    logf.close()
    return 0 if rep.get("ok") else 1


if __name__ == "__main__":
    # the frozen engine is a windowed app: an exception escaping here would open a
    # "Unhandled exception" box and keep ZBrush waiting, so every exception just ends it
    try:
        code = main(sys.argv)
    except BaseException:
        code = 3
        try:
            with open(os.path.join(os.path.dirname(os.path.abspath(sys.executable if getattr(sys, "frozen", False)
                                                                   else __file__)), "..", "engine_error.txt"),
                      "a", encoding="utf-8") as fh:
                fh.write(time.strftime("%Y-%m-%d %H:%M:%S ") + traceback.format_exc() + "\n")
        except Exception:
            pass
    os._exit(code if isinstance(code, int) else 0)
