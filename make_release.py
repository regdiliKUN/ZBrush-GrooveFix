"""组装发布目录 release/GrooveFix_v<版本>/ 并打 zip。

    python make_release.py [版本号]

需要先有：build/{zh,en}/{2022,2025}/GrooveFix.txt（generate_plugin.py）、
build/seed.zsc（ZBrush 2022 编译出的任意 .zsc，安装时放在 .txt 旁边、时间改旧，
ZBrush 启动会自己重新编译）、dist/GrooveFixEngine（build_engine.bat）。
"""
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
VER = sys.argv[1] if len(sys.argv) > 1 else "1.0.2"

README = """ZBrush 沟槽修复插件（GrooveFix）v{ver}

修复 DynaMesh 后窄沟、衣褶、发缝两侧鼓起、粘连、被填浅或堵住的问题。
支持 ZBrush 2022 / 2024 / 2025 / 2026，中文、英文或日文界面。

第 1 步 安装
1.1 先关掉 ZBrush。
1.2 双击「安装.bat」，选 1（中文）、2（英文）或 3（日文）。
1.3 自动找不到 ZBrush 时，把 ZBrush 安装文件夹拖到「安装.bat」上再运行。
1.4 写不进去时，右键「安装.bat」选「以管理员身份运行」。

第 2 步 使用
2.1 启动 ZBrush，在 Z插件 菜单里找「沟槽修复」。
2.2 用遮罩沿沟涂一条带子，盖住受损那段，两端各多盖一点完好的沟。
2.3 点「修复预览」；满意点「应用」，不满意点「撤销修复」，调「修复范围 / 深度」再预览。
2.4 详细说明：面板里的「说明」按钮，或 docs\\manual_zh.html（英文 manual_en.html，日文 manual_ja.html）。

第 3 步 卸载
3.1 关掉 ZBrush，双击「卸载.bat」。

文件
- engine\\   计算程序（装到 C:\\ZGroove\\engine）
- build\\    插件脚本（2022 版给 2022/2024，2025 版给 2025/2026）
- docs\\     使用说明
"""


def main():
    seed = os.path.join(ROOT, "build", "seed.zsc")
    if not os.path.isfile(seed):
        raise SystemExit("缺 build/seed.zsc")
    out = os.path.join(ROOT, "release", "GrooveFix_v%s" % VER)
    if os.path.isdir(out):
        shutil.rmtree(out)
    os.makedirs(out)
    for f in ("安装.bat", "卸载.bat", "install.ps1"):
        shutil.copy(os.path.join(ROOT, "package", f), out)
    for lang in ("zh", "en", "ja"):
        for ver in ("2022", "2025"):
            d = os.path.join(out, "build", lang, ver)
            os.makedirs(d)
            shutil.copy(os.path.join(ROOT, "build", lang, ver, "GrooveFix.txt"), d)
    shutil.copy(seed, os.path.join(out, "build", "seed.zsc"))
    shutil.copytree(os.path.join(ROOT, "dist", "GrooveFixEngine"), os.path.join(out, "engine"))
    shutil.copytree(os.path.join(ROOT, "docs"), os.path.join(out, "docs"))
    with open(os.path.join(out, "使用说明.txt"), "w", encoding="utf-8-sig", newline="\r\n") as fh:
        fh.write(README.format(ver=VER))
    z = shutil.make_archive(out, "zip", os.path.dirname(out), os.path.basename(out))
    print(out)
    print(z, round(os.path.getsize(z) / 1e6, 1), "MB")


if __name__ == "__main__":
    main()
