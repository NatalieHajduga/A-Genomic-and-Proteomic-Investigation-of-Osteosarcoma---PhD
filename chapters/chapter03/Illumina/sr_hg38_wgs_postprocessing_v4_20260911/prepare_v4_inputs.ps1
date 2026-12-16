param(
    [string]$ManifestPath = 'D:\Hannah\short_read\short_read_R_analysis_7samples\metadata\samples.tsv',
    [string]$OutputRoot = 'D:\Hannah\short_read\short_read_R_analysis_7samples\post_proc\_new_runs\prepared_inputs',
    [string[]]$SampleId = @(),
    [string]$RegionsFile = '',
    [string]$DockerImage = 'genomic-meta-liftover:2026-08-06-v3',
    [string]$RtermPath = 'D:\Hannah\r\R-4.5.3\bin\x64\Rterm.exe'
)

$ErrorActionPreference = 'Stop'

function Assert-ProjectOutputPath {
    param([string]$Path)
    $full = [System.IO.Path]::GetFullPath($Path)
    $allowed = 'D:\Hannah\short_read\'
    if (-not $full.StartsWith($allowed, [System.StringComparison]::OrdinalIgnoreCase)) {
        throw "OutputRoot must remain under D:\Hannah\short_read: $full"
    }
    $full
}

function Write-MatchingVepSubset {
    param(
        [string]$SourceVep,
        [string]$RawQuery,
        [string]$DestinationVep
    )

    $keys = [System.Collections.Generic.HashSet[string]]::new(
        [System.StringComparer]::Ordinal
    )
    foreach ($line in [System.IO.File]::ReadLines($RawQuery)) {
        if ([string]::IsNullOrWhiteSpace($line)) { continue }
        $fields = $line.Split("`t")
        if ($fields.Count -ne 7) { throw "Unexpected bcftools query width in $RawQuery" }
        [void]$keys.Add("$($fields[0])_$($fields[1])_$($fields[2])/$($fields[3])")
    }

    $encoding = [System.Text.UTF8Encoding]::new($false)
    $writer = [System.IO.StreamWriter]::new($DestinationVep, $false, $encoding)
    $matched = 0
    try {
        foreach ($line in [System.IO.File]::ReadLines($SourceVep)) {
            if ($line.StartsWith('#')) {
                $writer.WriteLine($line)
                continue
            }
            if ([string]::IsNullOrWhiteSpace($line)) { continue }
            $uploaded = $line.Split("`t", 2)[0]
            if ($keys.Contains($uploaded)) {
                $writer.WriteLine($line)
                $matched++
            }
        }
    }
    finally {
        $writer.Dispose()
    }
    if ($matched -eq 0) { throw "No VEP rows matched the selected VCF subset." }
}

$OutputRoot = Assert-ProjectOutputPath $OutputRoot
if (-not (Test-Path -LiteralPath $ManifestPath -PathType Leaf)) {
    throw "Manifest not found: $ManifestPath"
}
if (-not (Test-Path -LiteralPath $RtermPath -PathType Leaf)) {
    throw "Console R executable not found: $RtermPath"
}
if ($RegionsFile -ne '' -and -not (Test-Path -LiteralPath $RegionsFile -PathType Leaf)) {
    throw "Regions file not found: $RegionsFile"
}
if (-not (Get-Command docker -ErrorAction SilentlyContinue)) { throw 'docker is unavailable.' }

$manifest = Import-Csv -LiteralPath $ManifestPath -Delimiter "`t"
$requiredColumns = @(
    'pipeline_id', 'biological_name', 'include_downstream', 'identity_status',
    'vcf_path', 'vep_path', 'note'
)
$missingColumns = $requiredColumns | Where-Object { $_ -notin $manifest[0].PSObject.Properties.Name }
if ($missingColumns.Count -gt 0) {
    throw "Manifest is missing columns: $($missingColumns -join ', ')"
}
if (($manifest.pipeline_id | Group-Object | Where-Object Count -gt 1).Count -gt 0) {
    throw 'Manifest contains duplicate pipeline IDs.'
}

$selected = $manifest | Where-Object include_downstream -EQ 'yes'
if ($SampleId.Count -gt 0) {
    $unknown = $SampleId | Where-Object { $_ -notin $manifest.pipeline_id }
    if ($unknown.Count -gt 0) { throw "Unknown SampleId value(s): $($unknown -join ', ')" }
    $selected = $selected | Where-Object pipeline_id -In $SampleId
}
if ($selected.Count -eq 0) { throw 'No samples selected.' }

$rawDir = Join-Path $OutputRoot 'raw_bcftools_query'
$variantDir = Join-Path $OutputRoot 'variant_tables'
$vepDir = Join-Path $OutputRoot 'vep'
$tmpDir = Join-Path $OutputRoot 'tmp'
$logDir = Join-Path $OutputRoot 'logs'
New-Item -ItemType Directory -Force -Path $rawDir, $variantDir, $vepDir, $tmpDir, $logDir |
    Out-Null

$builder = Join-Path $PSScriptRoot 'build_variant_table_v4.R'
if (-not (Test-Path -LiteralPath $builder -PathType Leaf)) {
    throw "Missing v4 table builder: $builder"
}

$env:TMP = $tmpDir
$env:TEMP = $tmpDir
$env:TMPDIR = $tmpDir
$summary = [System.Collections.Generic.List[object]]::new()

foreach ($row in $selected) {
    $sample = $row.pipeline_id
    $vcfPath = $row.vcf_path
    $vepPath = $row.vep_path
    foreach ($path in @($vcfPath, "$vcfPath.tbi", $vepPath)) {
        if (-not (Test-Path -LiteralPath $path -PathType Leaf)) {
            throw "Missing input for ${sample}: $path"
        }
    }

    $vepVersionOk = $false
    $vepAssemblyOk = $false
    $vepUploadedHeaderOk = $false
    foreach ($line in [System.IO.File]::ReadLines($vepPath)) {
        if ($line -eq '## ENSEMBL VARIANT EFFECT PREDICTOR v116.0') {
            $vepVersionOk = $true
        }
        if ($line -eq '## assembly version GRCh38.p14' -or
            $line -eq '## assembly version GRCh38') {
            $vepAssemblyOk = $true
        }
        if ($line.StartsWith('#Uploaded_variation')) {
            $vepUploadedHeaderOk = $true
            break
        }
    }
    if (-not $vepVersionOk -or -not $vepAssemblyOk -or -not $vepUploadedHeaderOk) {
        throw "VEP version/build/header validation failed for $sample"
    }

    $vcfDirectory = Split-Path -Parent $vcfPath
    $vcfName = Split-Path -Leaf $vcfPath
    $rawName = "PON.vs.$sample.bcftools_query.txt"
    $rawPath = Join-Path $rawDir $rawName

    $dockerArguments = @(
        'run', '--rm',
        '--mount', "type=bind,src=$vcfDirectory,dst=/input,readonly",
        '--mount', "type=bind,src=$rawDir,dst=/output"
    )
    if ($RegionsFile -ne '') {
        $regionsDirectory = Split-Path -Parent ([System.IO.Path]::GetFullPath($RegionsFile))
        $regionsName = Split-Path -Leaf $RegionsFile
        $dockerArguments += @(
            '--mount', "type=bind,src=$regionsDirectory,dst=/regions,readonly"
        )
    }
    $dockerArguments += @(
        $DockerImage,
        'bcftools', 'query', '-s', $sample,
        '-i', 'FILTER="PASS"',
        '-f', "%CHROM`t%POS`t%REF`t%ALT[`t%AD`t%DP`t%AF]`n"
    )
    if ($RegionsFile -ne '') {
        $dockerArguments += @('-R', "/regions/$regionsName")
    }
    $dockerArguments += @('-o', "/output/$rawName", "/input/$vcfName")

    & docker @dockerArguments
    if ($LASTEXITCODE -ne 0) { throw "bcftools query failed for $sample" }
    if (-not (Test-Path -LiteralPath $rawPath) -or (Get-Item $rawPath).Length -eq 0) {
        throw "bcftools query produced no rows for $sample"
    }

    $variantPath = Join-Path $variantDir "PON.vs.$sample.tsv"
    $rLog = Join-Path $logDir "build_variant_table.$sample.log"
    $rOutput = & $RtermPath --vanilla --slave "--file=$builder" --args $rawPath $variantPath 2>&1
    $rOutput | Set-Content -LiteralPath $rLog
    if ($LASTEXITCODE -ne 0) { throw "v4 variant-table build failed for $sample; see $rLog" }

    $destinationVep = Join-Path $vepDir "PON.vs.$sample.tsv"
    if ($RegionsFile -eq '') {
        Copy-Item -LiteralPath $vepPath -Destination $destinationVep -Force
    } else {
        Write-MatchingVepSubset -SourceVep $vepPath -RawQuery $rawPath `
            -DestinationVep $destinationVep
    }

    $variantRows = ([System.IO.File]::ReadLines($variantPath) | Measure-Object -Line).Lines - 1
    $vepRows = ([System.IO.File]::ReadLines($destinationVep) |
        Where-Object { -not $_.StartsWith('#') } | Measure-Object -Line).Lines
    $summary.Add([pscustomobject]@{
        pipeline_id = $sample
        identity_status = $row.identity_status
        subset_mode = ($RegionsFile -ne '')
        variant_table_rows = $variantRows
        vep_rows = $vepRows
        source_vcf = $vcfPath
        source_vep = $vepPath
    })
}

$summaryPath = Join-Path $OutputRoot 'prepared_input_summary.tsv'
$summary | Export-Csv -LiteralPath $summaryPath -Delimiter "`t" -NoTypeInformation
Write-Output "Prepared v4 inputs: $OutputRoot"
Write-Output "Summary: $summaryPath"
