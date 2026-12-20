# Runs every [smoke-test] case in a process of its own and prints the call stack of each one that crashes.
# A crash ends MKF_tests.exe, so a whole-suite run shows only the first (ABT #1098).
# Usage: windows-crashes.ps1 <folder of MKF_tests.exe>
param([Parameter(Mandatory)][string]$Folder)
Set-Location $Folder
$cdb = "${env:ProgramFiles(x86)}\Windows Kits\10\Debuggers\x64\cdb.exe"
if (-not (Test-Path $cdb)) { throw "no debugger at $cdb" }
$names = & .\MKF_tests.exe "[smoke-test]" --list-tests --verbosity quiet | Where-Object { $_.Trim() }
if (-not $names) { throw "no smoke test listed" }
$env:_NT_SYMBOL_PATH = $Folder
$passed = 0; $failed = @(); $crashed = @()
foreach ($name in $names) {
    $spec = $name.Trim() -replace '([\\,\[\]"])', '\$1'
    $log = & .\MKF_tests.exe $spec --reporter compact 2>&1 | Out-String
    $code = $LASTEXITCODE
    if ($code -eq 0 -or $code -eq 4) { $passed++; continue }   # 4: every test skipped
    if ($log -notmatch 'fatal error condition' -and $code -gt 0) {
        $failed += $name; Write-Host "FAILED  $name"; Write-Host ($log.Substring([Math]::Max(0, $log.Length - 1500))); continue
    }
    $crashed += $name
    Write-Host "##[group]CRASHED $name (exit $code)"
    # -g: run to the first break, the access violation itself; kn: its call stack.
    & $cdb -g -G -lines -c ".exr -1; kn 40; q" .\MKF_tests.exe $spec 2>&1 | Select-String -NotMatch 'ModLoad|^\s*$' | Select-Object -Last 60 | ForEach-Object { Write-Host $_ }
    Write-Host "##[endgroup]"
}
Write-Host "one process per test: $passed passed, $($failed.Count) failed, $($crashed.Count) crashed"
$failed | ForEach-Object { Write-Host "  failed:  $_" }
$crashed | ForEach-Object { Write-Host "  crashed: $_" }
