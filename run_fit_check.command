#!/bin/bash
cd "$(dirname "$0")"
echo "Starting VSC Lineshape Fit & Residual Diagnostics..."
echo "(First-time setup may take 1-2 minutes to install packages.)"
julia --project=. -e 'using Pkg; Pkg.instantiate(); include("scripts/run_fit_check.jl")'