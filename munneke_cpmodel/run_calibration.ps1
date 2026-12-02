param([string]$Out = '')
$ErrorActionPreference = 'Stop'
$env:PYTHONIOENCODING = 'utf-8'
Set-Location -LiteralPath $PSScriptRoot
$runtimeRoot = Join-Path $PSScriptRoot 'runs\runtime'
$env:TEMP = Join-Path $runtimeRoot 'tmp'
$env:TMP = $env:TEMP
$env:MPLCONFIGDIR = Join-Path $runtimeRoot 'mpl'
$env:PYTHONPYCACHEPREFIX = Join-Path $runtimeRoot 'pycache'
$env:NUMBA_CACHE_DIR = Join-Path $runtimeRoot 'numba'
New-Item -ItemType Directory -Force -Path $env:TEMP,$env:MPLCONFIGDIR,$env:PYTHONPYCACHEPREFIX,$env:NUMBA_CACHE_DIR | Out-Null
if (-not $Out) { $Out = Join-Path $PSScriptRoot ('runs\calibration_' + (Get-Date -Format 'yyyyMMdd_HHmmss')) }
$calibrationPath = [IO.Path]::GetFullPath($Out, $PSScriptRoot)
$resultRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot 'runs')) + [IO.Path]::DirectorySeparatorChar
if (-not $calibrationPath.StartsWith($resultRoot,[StringComparison]::OrdinalIgnoreCase)) { throw '结果必须在本项目runs下' }
& 'D:\anaconda\envs\biomodel\python.exe' -u -m cpmodel.calibration --out $calibrationPath
exit $LASTEXITCODE
