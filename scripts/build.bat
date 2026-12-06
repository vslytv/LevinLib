@echo off
setlocal enabledelayedexpansion

cd /d "%~dp0.."

set ARGS=
set TEST=0
for %%a in (%*) do (
  if /i "%%a"=="--test" (
    set TEST=1
  ) else (
    set ARGS=!ARGS! %%a
  )
)

cmake -B build -A x64 !ARGS! || exit /b 1
cmake --build build --config Release --parallel || exit /b 1

if "!TEST!"=="1" ctest --test-dir build -C Release --output-on-failure || exit /b 1
