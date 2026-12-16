[CmdletBinding()]
param(
    [string]$ManifestPath = 'D:\Hannah\short_read\short_read_R_analysis_7samples\metadata\samples.tsv',
    [string]$OutputRoot = 'D:\Hannah\short_read\short_read_R_analysis_7samples\post_proc\_new_runs\prepared_inputs',
    [string[]]$SampleId = @(),
    [string]$RegionsFile = '',
    [string]$DockerImage = 'genomic-meta-liftover:2026-08-06-v3',
    [string]$RtermPath = 'D:\Hannah\r\R-4.5.3\bin\x64\Rterm.exe'
)

$ErrorActionPreference = 'Stop'

if ($PSVersionTable.PSVersion.Major -lt 7) {
    throw 'prepare_inputs_v5.ps1 requires PowerShell 7 so bcftools expressions retain their quotes.'
}

# PowerShell's Windows/Legacy modes remove embedded quotes from native arguments.
# Standard mode passes FILTER="PASS" to bcftools exactly as the v4 script intends.
$PSNativeCommandArgumentPassing = 'Standard'

$original = 'D:\Hannah\short_read\scripts\sr_hg38_wgs_postprocessing_v4_20260911\prepare_v4_inputs.ps1'
if (-not (Test-Path -LiteralPath $original -PathType Leaf)) {
    throw "Original v4 preparation script not found: $original"
}

& $original @PSBoundParameters
if ($LASTEXITCODE -ne 0) {
    throw "Original v4 preparation script returned exit code $LASTEXITCODE."
}
