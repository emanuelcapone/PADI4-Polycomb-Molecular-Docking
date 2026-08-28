# Script per la generazione automatica del PDF/A-2b conforme a Esse3 / Cineca (Unical)
$ErrorActionPreference = "Stop"

Write-Host "Compilazione / Normalizzazione in PDF/A-2b..." -ForegroundColor Cyan

$iccPath = "C:/Users/Emanuel/AppData/Local/Programs/MiKTeX/tex/generic/colorprofiles/sRGB.icc"

& mgs -dPDFA=2 -dBATCH -dNOPAUSE -dNOOUTERSAVE `
    "-sColorConversionStrategy=UseDeviceIndependentColor" `
    "-sProcessColorModel=DeviceRGB" `
    -sDEVICE=pdfwrite `
    -dPDFACompatibilityPolicy=1 `
    "-sOutputFile=Thesis_Capone_Emanuel_269099.pdf" `
    PDFA_def.ps main.pdf

if ($LASTEXITCODE -eq 0) {
    Write-Host "=== PDF/A-2b generato con successo! ===" -ForegroundColor Green
    Write-Host "File pronto per Esse3: Thesis_Capone_Emanuel_269099.pdf" -ForegroundColor Green
} else {
    Write-Host "Errore durante la generazione del PDF/A." -ForegroundColor Red
}
