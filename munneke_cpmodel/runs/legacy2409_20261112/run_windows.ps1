param(
    [int]$Beats = 2,
    [ValidateSet(25, 50)][int]$DtUs = 50,
    [string]$Out = '',
    [switch]$Resume,
    [switch]$Check
)
$ErrorActionPreference = 'Stop'
$projectRoot = $PSScriptRoot
Set-Location -LiteralPath $projectRoot
$runtimeRoot = Join-Path $projectRoot 'runs\runtime'
$env:TEMP = Join-Path $runtimeRoot 'tmp'
$env:TMP = $env:TEMP
$env:MPLCONFIGDIR = Join-Path $runtimeRoot 'mpl'
$env:PYTHONPYCACHEPREFIX = Join-Path $runtimeRoot 'pycache'
$env:NUMBA_CACHE_DIR = Join-Path $runtimeRoot 'numba'
New-Item -ItemType Directory -Force -Path $env:TEMP,$env:MPLCONFIGDIR,$env:PYTHONPYCACHEPREFIX,$env:NUMBA_CACHE_DIR | Out-Null
$pythonExe = 'D:\anaconda\envs\biomodel\python.exe'
$runArgs = @('-m','cpmodel','--beats',"$Beats",'--dt-us',"$DtUs")
if ($Out) { $runArgs += @('--out',$Out) }
if ($Resume) { $runArgs += '--resume' }
if ($Check) { $runArgs += '--check' }
& $pythonExe @runArgs
exit $LASTEXITCODE
