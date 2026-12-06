Set-Location (Join-Path $PSScriptRoot '..\..')
& python scripts/run_q2.py --workers 6 --until 07:10 2>&1 | Tee-Object -FilePath logs\run_q2_console.txt
