[CmdletBinding()]
param(
    [Parameter()]
    [string]$ConfigPath = (Join-Path $PSScriptRoot 'config.analysis.yaml'),

    [Parameter()]
    [string]$RtermPath = 'D:\Hannah\r\R-4.5.3\bin\x64\Rterm.exe',

    [Parameter()]
    [string]$TempRoot = 'D:\Hannah\short_read\_tmp\configured_analysis_v5',

    [Parameter()]
    [switch]$DryRun,

    [Parameter()]
    [string[]]$SampleId = @(),

    [Parameter()]
    [switch]$Resume,

    [Parameter()]
    [switch]$RefreshDerived,

    [Parameter()]
    [string]$RunDirectory = ''
)

$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest

$resolvedConfig = (Resolve-Path -LiteralPath $ConfigPath).Path
$resolvedRterm = (Resolve-Path -LiteralPath $RtermPath).Path
$runner = Join-Path $PSScriptRoot 'run_configured_analysis.R'
if (-not (Test-Path -LiteralPath $runner -PathType Leaf)) {
    throw "Missing R runner: $runner"
}

New-Item -ItemType Directory -Path $TempRoot -Force | Out-Null
$resolvedTemp = (Resolve-Path -LiteralPath $TempRoot).Path
if (-not $resolvedTemp.StartsWith('D:\', [System.StringComparison]::OrdinalIgnoreCase)) {
    throw "TempRoot must be on D:. Received: $resolvedTemp"
}

$env:TMP = $resolvedTemp
$env:TEMP = $resolvedTemp
$env:TMPDIR = $resolvedTemp

$arguments = @(
    '--vanilla',
    '--slave',
    "--file=$runner",
    '--args',
    $resolvedConfig
)
if ($DryRun) {
    $arguments += '--dry-run'
}
if ($SampleId.Count -gt 0) {
    $arguments += '--samples'
    $arguments += ($SampleId -join ',')
}
if ($Resume) {
    $arguments += '--resume'
}
if ($RefreshDerived) {
    $arguments += '--refresh-derived'
}
if ($RunDirectory -ne '') {
    $arguments += '--run-directory'
    $arguments += $RunDirectory
}

& $resolvedRterm @arguments
if ($LASTEXITCODE -ne 0) {
    throw "Configured analysis runner failed with exit code $LASTEXITCODE."
}
