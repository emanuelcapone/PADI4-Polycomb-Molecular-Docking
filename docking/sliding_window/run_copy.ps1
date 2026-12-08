$baseDir = "c:\Users\Emanuel\Desktop\Sliding Window"
$outputDir = Join-Path $baseDir "all_results"

if (-not (Test-Path $outputDir)) {
    New-Item -ItemType Directory -Path $outputDir -Force | Out-Null
}

$configs = @(
    @{ Folder = "01_RINGwt_7aa"; Peptide = "01_RING1wt" },
    @{ Folder = "02_RING1cit_7aa"; Peptide = "02_RING1cit" },
    @{ Folder = "03_RYBPwt_7aa"; Peptide = "03_RYBPwt" },
    @{ Folder = "04_RYBPcit53_7aa"; Peptide = "04_RYBPcit53" },
    @{ Folder = "05_RYBPcit56_7aa"; Peptide = "05_RYBPcit56" }
)

$copiedCount = 0

Write-Host "=== INIZIO COPIA E RINOMINA FILE RESULTS ===" -ForegroundColor Cyan

foreach ($config in $configs) {
    $srcFolder = Join-Path $baseDir $config.Folder "results"
    $peptide = $config.Peptide

    if (-not (Test-Path $srcFolder)) {
        Write-Host "Cartella non trovata: $srcFolder" -ForegroundColor Red
        continue
    }

    Write-Host "`nElaborazione cartella: $srcFolder" -ForegroundColor Yellow

    foreach ($targetType in @("domain", "monomer")) {
        $targetPath = Join-Path $srcFolder $targetType
        if (-not (Test-Path $targetPath)) { continue }

        $targetLabel = $targetType.ToUpper()

        $winDirs = Get-ChildItem -Path $targetPath -Directory
        foreach ($winDir in $winDirs) {
            if ($winDir.Name -match "^win(\d+)$") {
                $windowCode = "w$($Matches[1])"
                $files = Get-ChildItem -Path $winDir.FullName -File

                foreach ($file in $files) {
                    $newFname = ""
                    if ($file.Name -like "*.log") {
                        $newFname = "${peptide}_${windowCode}_${targetLabel}.log"
                    } elseif ($file.Name -like "*_out.pdbqt" -or $file.Name -like "*.pdbqt") {
                        $newFname = "${peptide}_${windowCode}_${targetLabel}_out.pdbqt"
                    } else {
                        continue
                    }

                    $dstPath = Join-Path $outputDir $newFname
                    Copy-Item -Path $file.FullName -Destination $dstPath -Force
                    Write-Host "  [COPIATO] $($file.Name) -> $newFname" -ForegroundColor Green
                    $copiedCount++
                }
            }
        }
    }
}

Write-Host "`nOperazione completata! Total file copiati: $copiedCount" -ForegroundColor Cyan
