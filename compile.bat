@echo off
echo ==========================================
echo    COMPILAZIONE DELLA TESI (LATEX)
echo ==========================================
echo.

:: Controlla se pdflatex e installato
where pdflatex >nul 2>nul
if %errorlevel% neq 0 (
    echo [ERRORE] pdflatex non e stato trovato nel sistema.
    echo Per favore, installa prima MiKTeX da https://miktex.org/download
    echo e assicurati che sia aggiunto al PATH di Windows.
    echo.
    pause
    exit /b 1
)

echo [1/4] Esecuzione di pdflatex (prima passata)...
pdflatex -synctex=1 -interaction=nonstopmode main.tex > nul

echo [2/4] Elaborazione della bibliografia con biber...
biber main > nul

echo [3/4] Esecuzione di pdflatex (seconda passata)...
pdflatex -synctex=1 -interaction=nonstopmode main.tex > nul

echo [4/4] Esecuzione di pdflatex (compilazione finale)...
pdflatex -synctex=1 -interaction=nonstopmode main.tex > nul

if exist main.pdf (
    echo.
    echo [SUCCESSO] La tesi e stata compilata con successo!
    echo Il file main.pdf e pronto per essere visualizzato.
) else (
    echo.
    echo [ERRORE] La compilazione e fallita. Controlla il file main.log per i dettagli.
)

echo.
pause
