@echo off
cd /d "%~dp0"
echo Starting VSC FTIR Analysis Dashboard...
echo (First-time setup may take a few minutes to install packages.)
julia --project=. -e "using Pkg; Pkg.instantiate(); include(\"scripts/run_main_analysis.jl\")"
if %errorlevel% neq 0 (
    echo.
    echo Something went wrong. Make sure Julia is installed and CSV files are inside data\.
    pause
)