"""由 zscript/GrooveFix_body.txt 生成 ZBrush 沟槽修复插件。

用法:
  python generate_plugin.py          -> build/{zh,en,ja}/{2022,2025}/GrooveFix.txt
  python generate_plugin.py --test   -> 另外生成 build/test/...（多一个带快捷键的自检按钮，只给虚拟机用）
2022 版给 2022/2024 用，2025 版给 2025/2026 用。
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
VERSION = "1.0.2"

TEXT = {
    "zh": {
        "pal": "沟槽修复",
        "b_prev": "修复预览",
        "h_prev": "先用遮罩盖住受损的那段沟（两端各多盖一点完好的沟），再点这里。计算完直接把结果放到当前模型上，改动处会淡淡地遮住。",
        "b_range": "修复范围",
        "h_range": "刻开的沟有多宽，100 = 和两端完好的沟一样宽。调小只修窄一点，调大连两侧更多鼓起一起去掉。",
        "b_depth": "深度",
        "h_depth": "刻开的沟有多深，100 = 和两端完好的沟一样深。",
        "b_apply": "应用",
        "h_apply": "满意时点：清掉预览用的遮罩，删掉备份。",
        "b_undo": "撤销修复",
        "h_undo": "回到修复前的模型（网格、多边形组、颜色和遮罩都恢复）。调参数后可以再点修复预览。",
        "b_useref": "用参考件",
        "h_useref": "打开后按参考件（DynaMesh 之前的原件）的沟形来修，不再按两端推算。",
        "b_setref": "设为参考",
        "h_setref": "选中 DynaMesh 之前保存的原件，点这里把它记为参考。原件要和要修的模型位置重合。",
        "b_clrref": "清除参考",
        "h_clrref": "不再使用参考件。",
        "l_ref0": "参考 未设置",
        "l_ref": "参考 ",
        "h_lref": "当前的参考件。",
        "b_help": "怎么用",
        "h_help": "打开使用说明。",
        "m_work": "沟槽修复计算中",
        "m_hint": "满意点「应用」；不满意点「撤销修复」，调整「修复范围」「深度」后再预览。",
        "m_nomesh": "当前选中的不是可编辑的 PolyMesh 3D 模型。请先把模型放到画布上并进入 Edit 模式。",
        "m_sdiv": "这个模型有细分级别。DynaMesh 后的模型本来没有细分；如确要修，请先删除细分（Del Lower / Del Higher）。",
        "m_layers": "这个模型有图层。修复会换掉网格，图层会丢失；请先在图层面板 Bake All。",
        "m_noeng": "找不到计算程序 C:/ZGroove/engine。请重新运行安装.bat。",
        "m_many": "SubTool 超过 512 个，暂不支持。",
        "m_noexp": "导出模型失败。请检查 C 盘空间，或者 C:/ZGroove 是否被删掉了。",
        "m_fail": "计算没有完成：",
        "m_nostart": "计算程序没有启动。请确认安装完整，杀毒软件没有拦截 C:/ZGroove/engine/GrooveFixEngine.exe。",
        "m_refmiss": "打开了「用参考件」但还没有参考。请先选中 DynaMesh 之前的原件，点「设为参考」。",
        "m_applied": "已应用，预览用的遮罩已清除。",
        "m_undone": "已恢复到修复前的模型。",
        "m_nopend": "没有待确认的修复。请先选中刚才修复的那个模型。",
        "m_noorig": "找不到修复前的备份，不能自动恢复。可以用 Ctrl+Z 退回。",
        "m_refset": "已设为参考：",
        "b_test": "GF Test",
        "b_test2": "GF Dyna",
        "h_test": "test build",
    },
    "en": {
        "pal": "Groove Fix",
        "b_prev": "Preview Repair",
        "h_prev": "Mask the damaged stretch of the groove (plus a little intact groove at both ends), then click. The result replaces the selected SubTool; the changed area is lightly masked.",
        "b_range": "Range",
        "h_range": "Width of the reopened groove. 100 = as wide as the intact groove at both ends.",
        "b_depth": "Depth",
        "h_depth": "Depth of the reopened groove. 100 = as deep as the intact groove at both ends.",
        "b_apply": "Apply",
        "h_apply": "Keep the repair: clears the preview mask and deletes the backup.",
        "b_undo": "Undo Repair",
        "h_undo": "Back to the model before the repair (mesh, polygroups, colours and mask).",
        "b_useref": "Use Reference",
        "h_useref": "Repair the groove after the reference (the model before DynaMesh) instead of the intact ends.",
        "b_setref": "Set Reference",
        "h_setref": "Select the copy saved before DynaMesh and click. It must sit at the same place as the model to repair.",
        "b_clrref": "Clear Ref",
        "h_clrref": "Stop using the reference.",
        "l_ref0": "Reference = not set",
        "l_ref": "Reference = ",
        "h_lref": "The current reference.",
        "b_help": "How To Use",
        "h_help": "Opens the manual.",
        "m_work": "Groove Fix is working",
        "m_hint": "Apply keeps it. Undo Repair goes back; change Range or Depth and preview again.",
        "m_nomesh": "The selected SubTool is not a PolyMesh 3D in Edit mode.",
        "m_sdiv": "This model has subdivision levels. A DynaMesh model has none; delete the levels first if you really want to repair it.",
        "m_layers": "This model has layers. The repair replaces the mesh and the layers would be lost; press Bake All first.",
        "m_noeng": "The engine C:/ZGroove/engine was not found. Run the installer again.",
        "m_many": "More than 512 SubTools are not supported.",
        "m_noexp": "The model could not be exported. Check the free space on C: and that C:/ZGroove exists.",
        "m_fail": "The repair did not finish: ",
        "m_nostart": "The engine did not start. Check the installation and that no antivirus blocks C:/ZGroove/engine/GrooveFixEngine.exe.",
        "m_refmiss": "Use Reference is on but no reference is set. Select the model from before DynaMesh and click Set Reference.",
        "m_applied": "Applied; the preview mask is cleared.",
        "m_undone": "The model is back as it was before the repair.",
        "m_nopend": "Nothing to confirm. Select the SubTool that was just repaired.",
        "m_noorig": "The backup from before the repair is missing. Use Ctrl+Z instead.",
        "m_refset": "Reference set: ",
        "b_test": "GF Test",
        "b_test2": "GF Dyna",
        "h_test": "test build",
    },
    "ja": {
        "pal": "溝修復",
        "b_prev": "修復プレビュー",
        "h_prev": "損傷した溝をマスクで覆い（両端の無傷の溝も少し含める）、ここを押します。結果は現在のモデルに入り、変更部分は薄くマスクされます。",
        "b_range": "修復幅",
        "h_range": "彫り直す溝の幅。100 = 両端の無傷の溝と同じ幅。小さくすると細く、大きくすると両側の盛り上がりも削ります。",
        "b_depth": "深さ",
        "h_depth": "彫り直す溝の深さ。100 = 両端の無傷の溝と同じ深さ。",
        "b_apply": "適用",
        "h_apply": "満足したら押します：プレビュー用マスクを消し、バックアップを削除します。",
        "b_undo": "修復を取り消す",
        "h_undo": "修復前のモデルに戻します（メッシュ・ポリグループ・色・マスク）。パラメータを変えて再プレビューできます。",
        "b_useref": "参照を使う",
        "h_useref": "オンにすると、両端からの推定ではなく参照モデル（DynaMesh 前の元モデル）の溝形で修復します。",
        "b_setref": "参照に設定",
        "h_setref": "DynaMesh 前に保存した元モデルを選んで押すと参照として記録します。修復するモデルと位置が重なっている必要があります。",
        "b_clrref": "参照を解除",
        "h_clrref": "参照モデルを使わなくなります。",
        "l_ref0": "参照＝未設定",
        "l_ref": "参照＝",
        "h_lref": "現在の参照モデル。",
        "b_help": "使い方",
        "h_help": "使い方の説明を開きます。",
        "m_work": "溝修復を計算中",
        "m_hint": "良ければ「適用」。だめなら「修復を取り消す」を押し、「修復幅」「深さ」を変えて再プレビュー。",
        "m_nomesh": "選択中のモデルは編集可能な PolyMesh 3D ではありません。キャンバスに置いて Edit モードにしてください。",
        "m_sdiv": "このモデルにはサブディビジョンレベルがあります。DynaMesh 後のモデルにはないはずです。修復するなら先に削除してください。",
        "m_layers": "このモデルにはレイヤーがあります。修復でメッシュが置き換わりレイヤーが失われるので、先に Bake All してください。",
        "m_noeng": "計算プログラム C:/ZGroove/engine が見つかりません。インストーラーを再実行してください。",
        "m_many": "サブツールが 512 個を超える場合は未対応です。",
        "m_noexp": "モデルの書き出しに失敗しました。C ドライブの空き容量と C:/ZGroove があるか確認してください。",
        "m_fail": "計算が完了しませんでした：",
        "m_nostart": "計算プログラムが起動しません。インストールと、ウイルス対策が C:/ZGroove/engine/GrooveFixEngine.exe を止めていないか確認して。",
        "m_refmiss": "「参照を使う」がオンですが参照が未設定です。DynaMesh 前の元モデルを選び「参照に設定」を押してください。",
        "m_applied": "適用しました。プレビュー用マスクを消しました。",
        "m_undone": "修復前のモデルに戻しました。",
        "m_nopend": "確認待ちの修復がありません。先ほど修復したモデルを選んでください。",
        "m_noorig": "修復前のバックアップがないため自動で戻せません。Ctrl+Z で戻してください。",
        "m_refset": "参照に設定しました：",
        "b_test": "GF Test",
        "b_test2": "GF Dyna",
        "h_test": "test build",
    },
}


def strmerge_chain(var, text):
    """把中文拆成 UTF-8 字节用 StrFromAsc 拼出来（直接写中文会乱码），每个 StrMerge 不超过 10 段。"""
    bs = list(text.encode("utf-8"))
    assert len(bs) < 250, (var, len(bs), text)
    lines = ["[VarSet,%s,[StrMerge,%s]]" % (var, ",".join("[StrFromAsc,%d]" % c for c in bs[:10]))]
    for i in range(10, len(bs), 9):
        lines.append("[VarSet,%s,[StrMerge,#%s,%s]]" % (var, var, ",".join("[StrFromAsc,%d]" % c for c in bs[i:i + 9])))
    return lines


def set_text(var, text):
    if text.isascii():
        assert len(text) < 250 and '"' not in text, var
        return ['[VarSet,%s,"%s"]' % (var, text)]
    return strmerge_chain(var, text)


def build(lang, ver, test=False):
    read = lambda n: open(os.path.join(HERE, "zscript", n), encoding="ascii").read().replace("\r\n", "\n")
    t = read("GrooveFix_body.txt").replace("__TEST__", read("GrooveFix_test.txt") if test else "")
    t = t.replace("__VERSION__", VERSION).replace("__LANG__", lang)
    t = t.replace("__MANUAL__", "manual_%s.html" % lang)
    t = t.replace('"ZPlugin:__pal__"', "#GFP_PAL")
    paths = sorted(set(re.findall(r'"ZPlugin:__pal__:__(\w+?)__"', t)))
    t = re.sub(r'"ZPlugin:__pal__:__(\w+?)__"', lambda m: "#GFP_" + m.group(1).upper(), t)
    # "ZPlugin:__pal__:__l_ref__", #X  inside StrMerge (prefix of a dynamic label)
    t = re.sub(r'"__(\w+?)__"', lambda m: "#GFX_" + m.group(1).upper(), t)
    head = ["// GENERATED by generate_plugin.py (pure ASCII; Chinese text is built with StrFromAsc at load time)",
            "[IConfig,%s]" % ver]
    T = TEXT[lang]
    for k in T:      # 按钮名里有半角冒号会被当成路径分隔符（2026 会崩溃）
        assert k[:2] not in ("b_", "l_", "pa") or ":" not in T[k], "colon in button name: " + T[k]
    for k, v in T.items():
        head.append('[VarDef,GFX_%s,""]' % k.upper())
        head += set_text("GFX_" + k.upper(), v)
    head += ['[VarDef,GFP_PAL,""]', '[VarSet,GFP_PAL,[StrMerge,"ZPlugin:",#GFX_PAL]]']
    for k in paths:
        head.append('[VarDef,GFP_%s,""]' % k.upper())
        head.append('[VarSet,GFP_%s,[StrMerge,"ZPlugin:",#GFX_PAL,":",#GFX_%s]]' % (k.upper(), k.upper()))
    t = "\n".join(head) + "\n" + t
    # dynamic label prefix "ZPlugin:<pal>:<l_ref>" used with StrMerge
    t = t.replace('[StrMerge,#GFP_L_REF,#GFSAFE]', '[StrMerge,#GFP_L_REF,#GFSAFE]')
    for v in set(re.findall(r"#(GF[XP]_\w+)", t)):
        assert "[VarDef,%s," % v in t, "no text for " + v
    t.encode("ascii")
    check(t)
    return t


def check(t):
    """ZScript 静默编译失败的几个常见原因，生成时就拦住。"""
    code = "\n".join(l for l in t.split("\n") if not l.strip().startswith("//"))
    for s in re.findall(r'"([^"]*)"', code):
        assert len(s.encode("utf-8")) <= 250, "string too long: " + s
        assert "[" not in s and "]" not in s, "bracket in string: " + s
    assert not re.search(r"__\w+__", code), re.search(r"__\w+__", code).group()
    plain = re.sub(r'"[^"]*"', '""', code)
    assert plain.count("[") == plain.count("]"), "unbalanced brackets"
    assert plain.count("(") == plain.count(")"), "unbalanced parentheses"
    variables = {v.lower() for v in re.findall(r"\[VarDef,(\w+)", code)}
    routines = {r.lower() for r in re.findall(r"\[RoutineDef,(\w+)", code)}
    assert not variables & routines, "variable/routine name clash: %s" % (variables & routines)
    for r in re.findall(r"\[RoutineCall,(\w+)", code):
        assert r.lower() in routines, "unknown routine " + r
    for v in re.findall(r"\[VarSet,(\w+)", code):
        assert v.lower() in variables, "undefined variable " + v
    for v in re.findall(r"\[VarInc,(\w+)", code):
        assert v.lower() in variables, "undefined variable " + v
    # bare variable names inside StrMerge compile silently into a broken script
    for m in re.finditer(r"\[StrMerge,", plain):
        depth, n, i = 1, 1, m.end()
        args, cur = [], ""
        while depth:
            c = plain[i]
            depth += (c == "[") - (c == "]")
            if c == "," and depth == 1:
                args.append(cur.strip())
                cur = ""
                n += 1
            elif depth >= 1:
                cur += c
            i += 1
        args.append(cur.strip())
        assert n <= 10, "StrMerge with %d parts" % n
        for a in args:
            assert not re.fullmatch(r"[A-Za-z_]\w*", a), "bare variable in StrMerge: " + a
            assert not a.startswith("("), "expression in StrMerge: " + a


def write(name, text):
    d = os.path.join(HERE, "build", name)
    os.makedirs(d, exist_ok=True)
    p = os.path.join(d, "GrooveFix.txt")
    open(p, "w", encoding="ascii", newline="\r\n").write(text)
    print("build/%s/GrooveFix.txt  %d bytes" % (name, os.path.getsize(p)))


if __name__ == "__main__":
    for lang in ("zh", "en", "ja"):
        for ver in ("2022", "2025"):
            write("%s/%s" % (lang, ver), build(lang, ver))
            if "--test" in sys.argv:
                write("test/%s/%s" % (lang, ver), build(lang, ver, True))
