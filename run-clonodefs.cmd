@echo off
setlocal EnableExtensions DisableDelayedExpansion
for %%I in ("%~dp0.") do set "PROJECT=%%~fI"
set "LOCAL_SETUP=%PROJECT%\.clonodefs"
set "UV_VERSION=0.13.10"
set "UV_EXE=%LOCAL_SETUP%\bin\uv-%UV_VERSION%.exe"
if /i "%PROCESSOR_ARCHITECTURE%"=="AMD64" goto ready_platform
if /i "%PROCESSOR_ARCHITEW6432%"=="AMD64" goto ready_platform
>&2 echo The ClonoDefs Windows launcher supports 64-bit Intel and AMD PCs.
exit /b 2

:ready_platform
if exist "%UV_EXE%" goto run
call :install_uv
if errorlevel 1 exit /b 2

:run
set "UV_CACHE_DIR=%LOCAL_SETUP%\cache"
set "UV_PYTHON_INSTALL_DIR=%LOCAL_SETUP%\python"
set "UV_PYTHON_BIN_DIR=%LOCAL_SETUP%\bin"
set "UV_PROJECT_ENVIRONMENT=%LOCAL_SETUP%\venv"
set "UV_PYTHON_INSTALL_BIN=0"
"%UV_EXE%" --no-config run --project "%PROJECT%" --locked --managed-python --python 3.14 --no-env-file --no-active clonodefs --install-tools %*
exit /b %errorlevel%

:install_uv
>&2 echo Setting up ClonoDefs in this folder. The first run downloads its tools.
set "STAGING=%LOCAL_SETUP%\uv-%RANDOM%-%RANDOM%"
mkdir "%STAGING%" || exit /b 2
set "CLONODEFS_UV_ARCHIVE=%STAGING%\uv.zip"
set "UV_SHA256=297b3881fe1adfb922becc2c1613202abb41dc83ea5ff43d472aa087ca1f8683"
curl.exe --fail --silent --show-error --location --retry 2 --connect-timeout 15 --max-time 240 --output "%CLONODEFS_UV_ARCHIVE%" "https://github.com/astral-sh/uv/releases/download/%UV_VERSION%/uv-x86_64-pc-windows-msvc.zip" || goto install_failed
rem Use .NET directly so checksum verification works without PowerShell modules.
powershell.exe -NoProfile -NonInteractive -Command ^
    "$ErrorActionPreference = 'Stop';" ^
    "$sha = [System.Security.Cryptography.SHA256]::Create();" ^
    "try { $bytes = [System.IO.File]::ReadAllBytes($env:CLONODEFS_UV_ARCHIVE);" ^
    "$hash = [System.BitConverter]::ToString($sha.ComputeHash($bytes)).Replace('-', '');" ^
    "if ($hash -ne $env:UV_SHA256) { throw 'The environment tool download failed its checksum.' }" ^
    "} finally { $sha.Dispose() }" || goto install_failed
tar.exe -xf "%CLONODEFS_UV_ARCHIVE%" -C "%STAGING%" uv.exe || goto install_failed
if not exist "%LOCAL_SETUP%\bin\" mkdir "%LOCAL_SETUP%\bin"
move /y "%STAGING%\uv.exe" "%UV_EXE%" >nul
if not exist "%UV_EXE%" goto install_failed
rmdir /s /q "%STAGING%"
exit /b 0

:install_failed
rmdir /s /q "%STAGING%"
>&2 echo ClonoDefs setup could not finish. See the error above.
exit /b 2
