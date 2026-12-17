@echo off
setlocal EnableExtensions DisableDelayedExpansion
title DPPP-rRNA Web UI
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "%~dp0tools\start_pipeline_web_windows.ps1"
set "DPPP_EXIT=%ERRORLEVEL%"
if not "%DPPP_EXIT%"=="0" pause
exit /b %DPPP_EXIT%
