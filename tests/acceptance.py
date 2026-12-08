"""验收：按任务书第 4 条逐项量化，并出截面图和斜视图，写成 HTML 报告。

python acceptance.py <输出目录>
用例：弯曲指节（两侧粘连 + 小桥）、衣褶（单侧凸粒 + 两侧粘连）、发缝（两侧粘连 + 小桥），
每个模型 4 种 DynaMesh 网格偏移（4 种不同的糊法），外加四边面输入。
"""
import html
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "engine"))
import run_case  # noqa: E402

CASES = []
for m in ("knuckle", "cloth", "hair"):
    for seed in (0, 1, 2, 3):
        CASES.append(dict(model_name=m, seed=seed, tag="%s_s%d" % (m, seed), pictures=(seed == 0)))
for m in ("knuckle", "cloth"):
    CASES.append(dict(model_name=m, seed=0, tag="%s_quad" % m, quads=True, pictures=False))

NAMES = {"knuckle": "弯曲指节", "cloth": "衣褶", "hair": "发缝"}


def fmt(v, nd=2):
    if v is None:
        return "-"
    if isinstance(v, float):
        return ("%." + str(nd) + "f") % v
    return str(v)


def run_isolated(c, out, tries=3):
    """Each case in its own process, like the plugin runs the engine: a native crash
    (seen now and then with these extension modules) costs one retry, not the whole run."""
    import subprocess
    row = os.path.join(out, c["tag"] + "_row.json")
    for k in range(tries):
        if os.path.exists(row):
            os.remove(row)
        rc = subprocess.call([sys.executable, "-X", "faulthandler", os.path.abspath(__file__), "--case",
                              json.dumps(c), out])
        if os.path.exists(row):
            with open(row, encoding="utf-8") as fh:
                return json.load(fh)
        print("case %s: process exit code %s without a result, retry" % (c["tag"], rc), flush=True)
    return dict(tag=c["tag"], ok=False, code="CRASH")


def one_case(c, out):
    r, rep = run_case.run(outdir=out, **c)
    with open(os.path.join(out, c["tag"] + "_row.json"), "w", encoding="utf-8") as fh:
        json.dump({k: v for k, v in r.items() if not k.startswith("_")}, fh, ensure_ascii=False,
                  default=lambda o: o.item() if hasattr(o, "item") else (o.tolist() if hasattr(o, "tolist") else str(o)))


def main(out):
    os.makedirs(out, exist_ok=True)
    rows = []
    for c in CASES:
        t0 = time.time()
        r = run_isolated(c, out)
        r["wall"] = round(time.time() - t0, 1)
        r["model"] = c["model_name"]
        rows.append(r)
    with open(os.path.join(out, "acceptance.json"), "w", encoding="utf-8") as fh:
        json.dump([{k: v for k, v in r.items() if not k.startswith("_")} for r in rows], fh, ensure_ascii=False, indent=1)
    # ---- verdicts per row
    def verdict(r):
        v = []
        ok = r.get("ok")
        v.append(("计算完成", ok))
        if not ok:
            return v
        dm = r.get("depth_ratio_damaged_mean") or 0
        dn = r.get("depth_ratio_damaged_min") or 0
        v.append(("堵住的沟段重新打开（沟深 ≥ 两端的 75%）", dn >= 0.75))
        v.append(("小桥全部打通", (r.get("tunnels_left") or 0) == 0))
        g = r.get("gap30_bump")
        if g:
            ref = (r.get("gap30_open") or [0, 0, 0])[1]
            v.append(("凸粒消失（凸粒处沟宽 ≥ 完好处的 80%）", g[1] >= 0.8 * ref))
        h = 0.42
        j = r.get("bottom_max_jump")
        v.append(("沟底自然接回两端（相邻截面沟深跳变 ≤ 1 个网格边长）", j is None or j <= h))
        v.append(("遮罩外网格一点没动", r.get("missing_outside_vertices") == 0 and r.get("missing_protected_faces") == 0))
        v.append(("只减不加（周围轮廓没被改）", (r.get("max_added_material") or 0) <= 1e-6))
        v.append(("没有新增破面", r.get("boundary_edges") == 0 and r.get("nonmanifold_edges") == 0
                  and r.get("orientation_conflicts") == 0))
        v.append(("没有自交", r.get("self_intersections") == 0))
        return v
    for r in rows:
        r["_verdict"] = verdict(r)
        r["_pass"] = all(x[1] for x in r["_verdict"])
    # ---- HTML
    L = ['<!DOCTYPE html><html lang="zh-CN"><head><meta charset="utf-8"><title>沟槽修复 验收报告</title>',
         '<style>body{font-family:"Microsoft YaHei",sans-serif;max-width:1180px;margin:24px auto;padding:0 16px;'
         'line-height:1.6;color:#222}table{border-collapse:collapse;margin:10px 0}td,th{border:1px solid #ccc;'
         'padding:4px 8px;font-size:13px;text-align:center}th{background:#f2ead9}.ok{color:#1a7f37;font-weight:bold}'
         '.bad{color:#c62828;font-weight:bold}img{max-width:100%;border:1px solid #ddd;margin:6px 0}'
         'h2{margin-top:34px;border-bottom:1px solid #ddd}</style></head><body>',
         "<h1>ZBrush 沟槽修复 验收报告</h1>",
         "<p>生成时间 %s。测试件是带窄沟的解析模型（真值），用模拟 DynaMesh（体素化 + 模糊）把窄的地方糊住，"
         "再按“沿受损段涂遮罩、两端多盖一点完好的沟”的方式给出遮罩，跑修复后和修复前、真值对比。"
         "每个模型用 4 种不同的体素网格偏移（糊法各不相同），另加四边面输入。</p>" % time.strftime("%Y-%m-%d %H:%M"),
         "<h2>汇总</h2><table><tr><th>用例</th><th>结论</th><th>糊住段沟深 修复前→后 / 两端</th><th>最浅处/两端</th>"
         "<th>小桥 修复前→后</th><th>凸粒处沟宽 前→后 / 完好处</th><th>沟底最大跳变</th><th>遮罩外改动</th>"
         "<th>多出的材料</th><th>破面</th><th>自交</th><th>擦边接触</th><th>耗时</th></tr>"]
    for r in rows:
        if not r.get("ok"):
            L.append("<tr><td>%s</td><td class=bad>失败 %s</td><td colspan=11></td></tr>" % (r["tag"], html.escape(str(r.get("code")))))
            continue
        df = r.get("depth_fused") or [None, None, None]
        tb = r.get("tunnel_bridge") or r.get("tunnel_fused")
        gb = r.get("gap30_bump")
        go = r.get("gap30_open") or [None, None, None]
        L.append("<tr><td>%s</td><td class=%s>%s</td><td>%s → %s / %s</td><td>%s</td><td>%s</td><td>%s</td><td>%s</td>"
                 "<td>%s 点 / %s 面</td><td>%s</td><td>%d</td><td>%d</td><td>%s</td><td>%ss</td></tr>" % (
                     r["tag"], "ok" if r["_pass"] else "bad", "通过" if r["_pass"] else "未通过",
                     fmt(df[0]), fmt(df[1]), fmt(r.get("ref_depth_input")), fmt(r.get("depth_ratio_damaged_min")),
                     ("%d → %d" % tuple(tb)) if tb else "-",
                     ("%s → %s / %s" % (fmt(gb[0]), fmt(gb[1]), fmt(go[1]))) if gb else "-",
                     fmt(r.get("bottom_max_jump")), r.get("missing_outside_vertices"), r.get("missing_protected_faces"),
                     fmt(r.get("max_added_material"), 6), (r.get("boundary_edges") or 0) + (r.get("nonmanifold_edges") or 0),
                     r.get("self_intersections") or 0, r.get("touching_pairs", "-"), r.get("seconds")))
    L.append("</table>")
    L.append("<p>沟深、沟宽的单位和模型相同（网格边长约 0.42）。“两端”指同一模型上没有被糊住的沟段。"
             "“擦边接触”是两片曲面只沿一条线或一个点相碰、并不互相穿插的情况，单独列出供参考。</p>")
    for m in ("knuckle", "cloth", "hair"):
        tag = "%s_s0" % m
        r = next((x for x in rows if x["tag"] == tag), None)
        if r is None:
            continue
        L.append("<h2>%s（%s）</h2>" % (NAMES[m], tag))
        L.append("<ul>%s</ul>" % "".join("<li class=%s>%s %s</li>" % ("ok" if ok else "bad", "✔" if ok else "✘", html.escape(name))
                                       for name, ok in r["_verdict"]))
        st = r.get("stats") or {}
        L.append("<p>计算程序识别：填平的沟 %s 段、粘连的桥 %s 处、凸粒 %s 处；需要人工确认的标记 %d 个。</p>" % (
            st.get("filled"), st.get("bridge"), st.get("bump"), len(r.get("flags") or [])))
        for img, cap in (("%s_sections.png" % tag, "截面（绿 = 真值，红 = DynaMesh 后，蓝 = 修复后）"),
                         ("%s_3d.png" % tag, "斜视（左 = DynaMesh 后，右 = 修复后）")):
            if os.path.isfile(os.path.join(out, img)):
                L.append("<p>%s</p><img src=\"%s\">" % (cap, img))
    L.append("</body></html>")
    with open(os.path.join(out, "验收报告.html"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))
    for r in rows:
        print(r["tag"], "PASS" if r["_pass"] else "FAIL", [n for n, ok in r["_verdict"] if not ok])


if __name__ == "__main__":
    if sys.argv[1] == "--case":
        one_case(json.loads(sys.argv[2]), sys.argv[3])
    else:
        main(sys.argv[1])
