$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskRuntime = Join-Path $taskRoot 'runs/runtime'
New-Item -ItemType Directory -Path $taskRuntime -Force | Out-Null
$env:TEMP = Join-Path $taskRuntime 'tmp'
$env:TMP = $env:TEMP
$env:MPLCONFIGDIR = Join-Path $taskRuntime 'matplotlib'
$env:PYTHONPYCACHEPREFIX = Join-Path $taskRuntime 'pycache'
$env:NUMBA_CACHE_DIR = Join-Path $taskRuntime 'numba'
$env:PYTHONIOENCODING = 'utf-8'
foreach ($taskPath in @($env:TEMP,$env:MPLCONFIGDIR,$env:PYTHONPYCACHEPREFIX,$env:NUMBA_CACHE_DIR)) {
    New-Item -ItemType Directory -Path $taskPath -Force | Out-Null
}
Push-Location -LiteralPath $taskRoot
try {
    & 'D:\anaconda\envs\biomodel\python.exe' -m pytest verification/test_export.py -q --basetemp=runs/runtime/pytest
    if ($LASTEXITCODE -ne 0) { throw "验证失败，退出码 $LASTEXITCODE" }
} finally { Pop-Location }
