@echo off
setlocal
set PYTHONUTF8=1
pushd "%~dp0"
python -X utf8 Fig1.py
set "FIG_EXIT=%ERRORLEVEL%"
if not "%FIG_EXIT%"=="0" pause
popd
exit /b %FIG_EXIT%
