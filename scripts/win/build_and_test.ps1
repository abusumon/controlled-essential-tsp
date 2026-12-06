Set-Location (Join-Path $PSScriptRoot '..\..')
$o = 'logs\build_win.txt'
"build start $(Get-Date)" | Out-File $o -Encoding utf8
& g++ -O2 -std=c++17 -o q1ga.exe src/q1ga.cpp 2>&1 | Out-File -Append $o -Encoding utf8
& g++ -O2 -std=c++17 -o q2gab.exe src/q2ga.cpp 2>&1 | Out-File -Append $o -Encoding utf8
& g++ -O2 -std=c++17 -o test_q2ga.exe tests/test_q2ga.cpp 2>&1 | Out-File -Append $o -Encoding utf8
& .\test_q2ga.exe 2>&1 | Out-File -Append $o -Encoding utf8
Remove-Item -Recurse -Force logs\reg -ErrorAction SilentlyContinue
& .\q1ga.exe --dir inputs --out logs\reg\q1 --inst eil51,st70 --runs 3 | Out-Null
& .\q2gab.exe --dir inputs --out logs\reg\q2 --inst eil51,st70 --runs 3 | Out-Null
& python scripts/check_regression.py logs\reg\q1 logs\reg\q2 2>&1 | Out-File -Append $o -Encoding utf8
"build end $(Get-Date)" | Out-File -Append $o -Encoding utf8
