@echo off
chcp 65001 >nul
setlocal
echo 请选择插件语言 / Choose the plugin language:
echo   1 = 中文 (Z插件 -^> 沟槽修复)
echo   2 = English (ZPlugin -^> Groove Fix)
choice /c 12 /n /t 20 /d 1 /m "1 / 2 : "
if errorlevel 2 (set "GFLANG=en") else (set "GFLANG=zh")
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1" %GFLANG% %*
echo.
pause
