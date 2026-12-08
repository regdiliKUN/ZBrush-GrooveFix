# ZBrush 沟槽修复（GrooveFix）安装 / 卸载脚本，由 安装.bat、卸载.bat 调用。
# 用法: install.ps1 [zh|en] [-uninstall] [ZBrush 安装目录 ...]
$ErrorActionPreference = 'Stop'
$root = Split-Path -Parent $MyInvocation.MyCommand.Path
$lang = 'zh'; $extra = @(); $remove = $false
foreach ($a in $args) {
  if ($a -eq 'zh' -or $a -eq 'en') { $lang = $a } elseif ($a -eq '-uninstall') { $remove = $true } elseif ($a) { $extra += $a }
}
Write-Host '== ZBrush 沟槽修复 / Groove Fix ==' -ForegroundColor Cyan
$home2 = 'C:\ZGroove'

function Find-ZBrush {
  # 给了目录就只处理给的目录；否则找各盘根目录、Program Files 下两层以内含 ZBrush.exe 的文件夹
  $list = New-Object System.Collections.Generic.List[string]
  if ($extra.Count) {
    foreach ($a in $extra) {
      if (Test-Path -LiteralPath (Join-Path $a 'ZBrush.exe')) { $list.Add((Resolve-Path -LiteralPath $a).Path) }
      else { Write-Host "这个文件夹里没有 ZBrush.exe：$a" -ForegroundColor Yellow }
    }
    return $list
  }
  $roots = @()
  foreach ($d in Get-PSDrive -PSProvider FileSystem) {
    if (-not $d.Root -or -not (Test-Path $d.Root)) { continue }
    $roots += $d.Root
    foreach ($pf in 'Program Files', 'Program Files (x86)') { $p = Join-Path $d.Root $pf; if (Test-Path $p) { $roots += $p } }
  }
  foreach ($r in $roots) {
    Get-ChildItem -LiteralPath $r -Directory -ErrorAction SilentlyContinue | ForEach-Object {
      if (Test-Path -LiteralPath (Join-Path $_.FullName 'ZBrush.exe')) { $list.Add($_.FullName) }
      Get-ChildItem -LiteralPath $_.FullName -Directory -ErrorAction SilentlyContinue | ForEach-Object {
        if (Test-Path -LiteralPath (Join-Path $_.FullName 'ZBrush.exe')) { $list.Add($_.FullName) }
      }
    }
  }
  return $list | Select-Object -Unique
}

# 主版本号（2022/2024/2025/2026...）：先看 ZBrush.exe 的版本信息，再看文件夹名
function Get-ZbVersion([string]$z) {
  try { if ((Get-Item -LiteralPath (Join-Path $z 'ZBrush.exe')).VersionInfo.ProductVersion -match '(20\d\d)') { return [int]$Matches[1] } } catch {}
  if ((Split-Path $z -Leaf) -match '(20\d\d)') { return [int]$Matches[1] }
  return 0
}

if (Get-Process ZBrush -ErrorAction SilentlyContinue) {
  Write-Host '请先关闭 ZBrush，再运行一次。 / Close ZBrush first.' -ForegroundColor Yellow
  exit 1
}

# 计算程序和说明
if (-not $remove) {
  try {
    New-Item -ItemType Directory -Force "$home2\engine", "$home2\docs", "$home2\work" | Out-Null
    robocopy (Join-Path $root 'engine') "$home2\engine" /MIR /NFL /NDL /NJH /NJS /NP | Out-Null
    if ($LASTEXITCODE -ge 8) { throw "robocopy $LASTEXITCODE" }
    Copy-Item (Join-Path $root 'docs\*') "$home2\docs" -Force
    Write-Host "计算程序 -> $home2\engine" -ForegroundColor Green
  } catch {
    Write-Host "写不进 $home2：$($_.Exception.Message)" -ForegroundColor Red
    Write-Host '  请右键 安装.bat，选「以管理员身份运行」。'
    exit 1
  }
}

$done = 0; $failed = 0
foreach ($z in (Find-ZBrush)) {
  $plug = Join-Path $z 'ZStartup\ZPlugs64'
  if (-not (Test-Path -LiteralPath $plug)) { $plug = Join-Path $z 'ZData\ZPlugs64' }   # 2026 起插件目录在 ZData
  if (-not (Test-Path -LiteralPath $plug)) { continue }
  $txt = Join-Path $plug 'GrooveFix.txt'; $zsc = Join-Path $plug 'GrooveFix.zsc'
  try {
    if ($remove) {
      $hit = $false
      foreach ($f in $txt, $zsc) { if (Test-Path -LiteralPath $f) { Remove-Item -LiteralPath $f -Force; $hit = $true } }
      if ($hit) { Write-Host "已卸载：$plug"; $done++ }
      continue
    }
    $major = Get-ZbVersion $z
    $build = if ($major -gt 0 -and $major -le 2024) { '2022' } else { '2025' }
    Copy-Item -LiteralPath (Join-Path $root "build\$lang\$build\GrooveFix.txt") $txt -Force
    (Get-Item -LiteralPath $txt).LastWriteTime = Get-Date
    # 同目录放一个比 .txt 旧的 .zsc，ZBrush 启动时就会自己重新编译，不用手动载入
    Copy-Item -LiteralPath (Join-Path $root 'build\seed.zsc') $zsc -Force
    (Get-Item -LiteralPath $zsc).LastWriteTime = (Get-Date).AddDays(-1)
    Write-Host "已安装：$plug  （ZBrush $major，$lang）" -ForegroundColor Green
    $done++
  } catch {
    $failed++
    Write-Host "写不进去：$plug" -ForegroundColor Red
    Write-Host '  请右键 安装.bat（或 卸载.bat），选「以管理员身份运行」。'
  }
}
if ($remove) {
  if (Test-Path $home2) { Remove-Item $home2 -Recurse -Force -ErrorAction SilentlyContinue; Write-Host "已删除 $home2" }
  if ($done -eq 0 -and $failed -eq 0) { Write-Host '没有找到已安装的沟槽修复插件。' }
  exit $failed
}
if ($done -eq 0 -and $failed -eq 0) {
  Write-Host '没有自动找到 ZBrush。请把 ZBrush 的安装文件夹拖到 安装.bat 上再运行一次。' -ForegroundColor Yellow
  exit 1
}
Write-Host ''
Write-Host '完成。启动 ZBrush 后在 Z插件 菜单里找「沟槽修复」。 / Done: ZPlugin > Groove Fix.' -ForegroundColor Cyan
exit $failed
