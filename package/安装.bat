@echo off
chcp 65001 >nul
setlocal
echo 请选择插件语言 / Choose the plugin language / 言語を選択:
echo   1 = 中文 (Z插件 -^> 沟槽修复)
echo   2 = English (ZPlugin -^> Groove Fix)
echo   3 = 日本語 (Zプラグイン -^> 溝修復)
choice /c 123 /n /t 20 /d 1 /m "1 / 2 / 3 : "
if errorlevel 3 (set "GFLANG=ja") else if errorlevel 2 (set "GFLANG=en") else (set "GFLANG=zh")
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1" %GFLANG% %*
echo.
pause
