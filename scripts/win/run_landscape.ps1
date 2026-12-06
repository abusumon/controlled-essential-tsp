Set-Location (Join-Path $PSScriptRoot '..\..')
& g++ -O2 -std=c++17 -o landscape.exe src/landscape.cpp 2>&1 | Out-File logs\build_landscape.txt
& python scripts/run_landscape.py 2>&1 | Tee-Object -FilePath logs\run_landscape_console.txt
