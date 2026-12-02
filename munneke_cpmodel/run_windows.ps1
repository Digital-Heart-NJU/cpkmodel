param(
    [double]$Duration = 0.85,
    [double]$DtUs = 31.25,
    [string]$Out = '',
    [string]$Checkpoint = '',
    [switch]$NoPlot
)
$ErrorActionPreference = 'Stop'
$taskRoot = $PSScriptRoot
$taskRuntime = Join-Path $taskRoot 'runs/runtime'
New-Item -ItemType Directory -Path $taskRuntime -Force | Out-Null
$env:TEMP = Join-Path $taskRuntime 'tmp'
$env:TMP = $env:TEMP
$env:MPLCONFIGDIR = Join-Path $taskRuntime 'matplotlib'
$env:PYTHONPYCACHEPREFIX = Join-Path $taskRuntime 'pycache'
$env:NUMBA_CACHE_DIR = Join-Path $taskRuntime 'numba'
foreach ($taskPath in @($env:TEMP,$env:MPLCONFIGDIR,$env:PYTHONPYCACHEPREFIX,$env:NUMBA_CACHE_DIR)) {
    New-Item -ItemType Directory -Path $taskPath -Force | Out-Null
}
$env:PYTHONIOENCODING = 'utf-8'
$taskArgs = @('-m','cpmodel','--duration',"$Duration",'--dt-us',"$DtUs")
if ($Out) { $taskArgs += @('--out',$Out) }
if ($Checkpoint) { $taskArgs += @('--checkpoint',$Checkpoint) }
if ($NoPlot) { $taskArgs += '--no-plot' }
Push-Location -LiteralPath $taskRoot
try {
    & 'D:\anaconda\envs\biomodel\python.exe' @taskArgs
    if ($LASTEXITCODE -ne 0) { throw "模型运行失败，退出码 $LASTEXITCODE" }
} finally { Pop-Location }
