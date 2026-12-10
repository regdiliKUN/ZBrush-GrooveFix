@echo off
chcp 65001 >nul
rem Re-run in a fresh cmd that reads this file as UTF-8 from the start; switching the code page
rem mid-file makes cmd lose its place after printing non-ASCII text (stray "is not recognized" errors).
if not "%ZB_UTF8_RUN%"=="1" (
  set "ZB_UTF8_RUN=1"
  cmd /d /c call "%~f0" %*
  exit /b
)
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0install.ps1" -uninstall %*
echo.
pause
