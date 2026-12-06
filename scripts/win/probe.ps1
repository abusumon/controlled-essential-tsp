$o = Join-Path $PSScriptRoot '..\..\logs\probe.txt'
"cores=$env:NUMBER_OF_PROCESSORS" | Out-File $o
Get-CimInstance Win32_Processor | Select-Object Name,NumberOfCores,NumberOfLogicalProcessors | Out-String | Out-File -Append $o
"ramGB=" + [math]::Round((Get-CimInstance Win32_ComputerSystem).TotalPhysicalMemory/1GB,1) | Out-File -Append $o
foreach ($c in 'g++','python','py','wsl') { $p = (Get-Command $c -ErrorAction SilentlyContinue).Source; "$c -> $p" | Out-File -Append $o }
try { (& g++ --version 2>&1 | Select-Object -First 1) | Out-File -Append $o } catch { "g++ failed" | Out-File -Append $o }
try { (& python --version 2>&1) | Out-File -Append $o } catch { "python failed" | Out-File -Append $o }
try { (& python -c "import numpy,scipy,pandas;print('np ok')" 2>&1) | Out-File -Append $o } catch { "py libs failed" | Out-File -Append $o }
try { (& wsl -l -v 2>&1) | Out-File -Append $o } catch {}
"done" | Out-File -Append $o
