# Author: Haixing Fang
# Email: haixingfang868@gmail.com
#
# Default build is one-folder: the executable runs beside its _internal folder
# and never extracts to %TEMP%. One-file is kept behind -OneFile for machines
# whose temporary folder accepts PyInstaller's hardened directory creation.
param([switch]$OneFile)
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
$pythonExe = Join-Path $PSScriptRoot '.venv\Scripts\python.exe'
if (-not (Test-Path -LiteralPath $pythonExe)) {
    throw 'Create .venv and install requirements-build.txt first; see README.md.'
}
$bundleMode = if ($OneFile) { '--onefile' } else { '--onedir' }
$outputDirectory = Join-Path $PSScriptRoot 'dist'
$workDirectory = Join-Path $PSScriptRoot 'build'
New-Item -ItemType Directory -Path $workDirectory -Force | Out-Null

# Sources are absolute because --specpath moves the spec into build/, where
# relative data paths would resolve against the wrong directory.
$dataSets = @(
    'xdiffcalculator\detectors.json;xdiffcalculator',
    'xdiffcalculator\examples;xdiffcalculator\examples',
    'xdiffcalculator\assets;xdiffcalculator\assets',
    'xdiffcalculator\spectra;xdiffcalculator\spectra'
) | ForEach-Object {
    $parts = $_ -split ';'
    '{0};{1}' -f (Join-Path $PSScriptRoot $parts[0]), $parts[1]
}

$arguments = @(
    '--noconfirm', '--clean', '--windowed', $bundleMode,
    '--distpath', $outputDirectory,
    '--workpath', $workDirectory,
    '--specpath', $workDirectory,
    '--name', 'XDiffCalculator',
    '--icon', (Join-Path $PSScriptRoot 'xdiffcalculator\assets\XDiffCalculator.ico'),
    '--copy-metadata', 'gemmi'
)
foreach ($dataSet in $dataSets) {
    $arguments += @('--add-data', $dataSet)
}
$arguments += (Join-Path $PSScriptRoot 'app.py')

& $pythonExe -m PyInstaller @arguments
if ($LASTEXITCODE -ne 0) { throw 'Executable build failed.' }

# PyInstaller puts one-folder output in dist/XDiffCalculator/. Lift the
# executable and its _internal folder one level so the run path stays
# dist/XDiffCalculator.exe, as it was for the one-file build.
if (-not $OneFile) {
    $bundleDirectory = Join-Path $outputDirectory 'XDiffCalculator'
    $existingInternal = Join-Path $outputDirectory '_internal'
    if (Test-Path -LiteralPath $existingInternal) {
        Remove-Item -LiteralPath $existingInternal -Recurse -Force
    }
    Get-ChildItem -LiteralPath $bundleDirectory | ForEach-Object {
        Move-Item -LiteralPath $_.FullName -Destination $outputDirectory -Force
    }
    Remove-Item -LiteralPath $bundleDirectory -Recurse -Force
}
