**简体中文** | [English](README.en.md) | [日本語](README.ja.md)

# 沟槽修复 GrooveFix · ZBrush 插件

DynaMesh 以后，手指缝、衣褶、发缝这类窄沟，两侧常常往沟里鼓、粘在一起，把沟填浅或者堵死。
这个插件按两端还完好的沟形，把受损那一段重新刻开：去掉伸进沟里的凸粒，打通横跨两壁的“小桥”，沟底自然接回两端。

- 实测通过：**ZBrush 2022.0.5 / 2024.0.4 / 2025.0.1 / 2026.1**，有中文版和英文版
- v1.0.2 新增日文版（日本語）：界面和计算报告都是日文，功能代码与中英文版相同
- 只改遮罩盖住的地方，遮罩外一个点都不动，也不会把整件重新网格化
- 可以先预览，不满意一键撤销：网格、多边形组、颜色、遮罩全部原样恢复
- 可以拿 DynaMesh 之前存下的原件当参考，受损段很长时按原件刻
- 自带计算程序，不需要装 Python

![真实 DynaMesh 衣褶修复前后](docs/before_after_cloth.png)

ZBrush 里 DynaMesh（分辨率 192）后的衣褶。左：DynaMesh 后，沟被糊平、两壁粘连。右：修复后。

> 觉得好用的话，点个 ⭐ Star 支持一下 · If you find it useful, please give it a ⭐ Star!

## 安装

1. 在 [Releases](../../releases) 里下载 `GrooveFix_v1.0.2.zip`，完整解压。
2. 关闭 ZBrush，双击 `安装.bat`，按 **1 = 中文**、**2 = English** 或 **3 = 日本語**。
   - 没找到 ZBrush 时，把 ZBrush 的安装文件夹拖到 `安装.bat` 上。
   - 提示写不进去时，右键选「以管理员身份运行」。
3. 打开 ZBrush，在 **Z插件 → 沟槽修复** 里使用。第一次启动会自动编译插件。

插件文件装进每个找到的 ZBrush，计算程序装在 `C:\ZGroove`。
卸载：关闭 ZBrush，双击 `卸载.bat`。

## 用法

<img src="docs/panel.png" width="200" alt="插件面板">

1. 选中 DynaMesh 后的模型。不能有细分级别和图层。
2. 按住 Ctrl，沿着沟涂一条遮罩带子，盖住受损那一段。两端各多盖一点还完好的沟，大约一两个沟宽。
   一次可以涂好几段，每段单独处理。
3. 点 **修复预览**。改过的地方会淡淡地遮住；需要人工确认的位置用深色遮罩标出。
4. 从斜侧面看效果：
   - 满意，点 **应用**，清掉预览遮罩。
   - 不满意，点 **撤销修复** 回到原样，调滑条后再预览。
   - 预览还没应用时直接再点「修复预览」，会先退回原样，再按新参数算。

| 按钮 / 滑条 | 说明 |
|---|---|
| **修复范围** | 刻开的沟有多宽。100 = 和两端完好的沟一样宽；调小多保留两侧的肉，调大连更多鼓起一起去掉 |
| **深度** | 刻开的沟有多深。100 = 和两端一样深；两端本身也被填浅时，可以调到 120～150 |
| **设为参考 / 用参考件 / 清除参考** | 用 DynaMesh 前的原件（位置要重合）当沟形，适合受损段很长、或两端都不完好。原件可以是几块互相穿插的零件 |
| **怎么用** | 打开完整的使用说明 |

计算时会弹出一个黑色命令行窗口，算完会自动关，中途别关它。
完整说明见 [docs/manual_zh.html](docs/manual_zh.html)。

## 限制

- 只修沟，不会往模型上加料；也修不了本来就没有的沟。
- 紧挨沟尽头的凸粒可能识别不到。
- 沟底比一个网格边长还细的残缝可能会留下。
- 同一输入算两次，结果可能有很小的局部差别，大约十分之一个边长。
- 计算程序偶尔会在 numpy / libigl 里崩溃，原因还没查到。崩了会自动重试，最多 3 次；还不行就提示再点一次「修复预览」。
  每次崩溃都会记录在 `C:\ZGroove\crash_log.txt`。
- 没有测过 ZBrush 2027。

## 原理

1. 插件把当前子工具和遮罩导出成 OBJ，交给计算程序。
   ZBrush 只在 Colorize 打开时才把遮罩写进 OBJ，所以插件会临时打开 Colorize，算完再恢复。
2. 计算程序沿遮罩带找出沟的中心线，逐个截面测量沟宽和沟深。
   然后按两端完好的截面插值出受损段应有的沟形，或者直接用参考件。
3. 每个截面会被分成几类：完好、被填浅、粘死、横着粘住的小桥、伸进沟里的凸粒。
4. 按需要刻掉的部分建一个“刻沟体”（marching cubes），再用 manifold3d 做布尔差集，
   清掉碎面，只把遮罩内的面写回去。没改动的行按原文复制。
5. 插件把结果导入回当前子工具。撤销时导入计算前另存的原件，逐位还原。

做这个插件时测出来的几条 ZBrush 规律：
- 没上色的模型导出 OBJ 时不带遮罩（没有 `#MRGB`），要先开 Colorize。导入带 `#MRGB` 的 OBJ 会自动把 Colorize 打开。
- DynaMesh 的体素大小约等于 1 / 分辨率个“内部单位”，和模型尺寸无关。想模拟某个体素大小，先把 OBJ 缩小再导入。
- 2026 的默认快捷键里，Ctrl+Shift+8 被「Store Config」占了。

## 验收

- 离线验收：3 种带窄沟的模型，每种模拟 4 种 DynaMesh 糊法，另加四边面输入，共 14 例全部通过。
  - 遮罩外改动 0 点。
  - 没加料，没破面，没自交。
  - 详见 [验收/验收报告.html](验收/验收报告.html)。
- 真实 ZBrush DynaMesh 件：
  - 衣褶：沟深恢复到两端的 85%～100%，小桥全部打通。
  - 指节：最浅处恢复到 79%，平均 91%。
- 四个版本都在干净的虚拟机里跑完整流程：修复预览 → 撤销修复（逐点还原）→ 再预览 → 应用。
  测试件包括合成件、真实 DynaMesh 件和没上色的模型。
- 发布包在虚拟机里解压、安装、卸载、首次启动自动编译，四个版本都通过。

详见 [验收记录.md](验收记录.md)。

## 修改 / 构建

```
python generate_plugin.py          # 生成 build/{zh,en,ja}/{2022,2025}/GrooveFix.txt
py -3.12 -m venv .venv312
.venv312\Scripts\python -m pip install -r requirements.txt
build_engine.bat                   # 打包计算程序到 dist/GrooveFixEngine
python make_release.py 1.0.2       # 组装 release/GrooveFix_v1.0.2/ 和 zip
```

- 插件源文件是 `zscript/GrooveFix_body.txt`，界面文字在 `generate_plugin.py` 里。
  2022 版给 2022 和 2024 用，2025 版给 2025 和 2026 用。
- 计算程序源码在 `engine/`，入口是 `gf_engine.py`。
  它分成看守进程和工作进程：工作进程崩了就重试，并关掉 Windows 的崩溃弹窗，免得 ZBrush 一直等。
- `build/seed.zsc` 是用 ZBrush 2022 编译出来的。安装时把它放在插件旁边并改成旧时间，ZBrush 启动时就会自己重新编译。
- 离线测试：`python tests/acceptance.py` 生成 `验收/验收报告.html`。

请用 Python 3.12 打包。3.14 下原生扩展的偶发崩溃更多。

---

## English

**GrooveFix** repairs narrow grooves that DynaMesh has damaged: finger gaps, cloth folds, hair partings.
When the two walls bulge in, fuse together or fill the groove, it re-cuts the damaged stretch from the groove shape at the intact ends.
It removes lumps that stick into the groove and opens the "bridges" across it.

- Tested on ZBrush 2022.0.5 / 2024.0.4 / 2025.0.1 / 2026.1, Chinese and English UI (Japanese UI added in v1.0.2).
- Only the masked area changes. Nothing outside the mask moves, and the mesh is not remeshed.
- Preview and one-click undo. Undo restores mesh, polygroups, polypaint and mask exactly.
- Optional reference mesh: the pre-DynaMesh original.
- The engine is bundled, so no Python install is needed.

**Install:** download the zip from Releases, unzip it, close ZBrush and run `安装.bat`. Choose `2` for English (`3` = Japanese).
The plugin appears under **ZPlugin → Groove Fix**. The engine goes to `C:\ZGroove`.
To uninstall, run `卸载.bat`.

**Use:**
1. Ctrl-paint a mask strip along the damaged stretch, with a little intact groove at each end.
2. Click **Preview Repair**.
3. Click **Apply** if you like the result. Otherwise click **Undo Repair**, adjust **Range / Depth**, and preview again.

See [docs/manual_en.html](docs/manual_en.html).

GNU AGPL-3.0 License.
