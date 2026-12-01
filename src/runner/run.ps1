param(
    [ValidateSet('planar','spatial','both')][string]$Mode='both',
    [ValidateSet('run','checks','plan','report')][string]$Action='run',
    [ValidateRange(1,2)][int]$Workers=2,
    [ValidateRange(1024,16384)][int]$MemoryMiB=4096,
    [ValidateRange(0,86400)][int]$Seconds=7200,
    [ValidateRange(1,3600)][int]$StartupSeconds=300,
    [ValidateRange(128,2048)][int]$Precision=512,
    [ValidateRange(1,2147483647)][int]$MaxBoxes=3000000,
    [string[]]$Graphs=@('all'),
    [string]$OutputDirectory='',
    [switch]$Fresh,
    [switch]$AllowConcurrentRuns,
    [string]$JuliaPath=(Join-Path $env:USERPROFILE '.julia/juliaup/julia-1.12.7+0.x64.w64.mingw32/bin/julia.exe')
)
$ErrorActionPreference='Stop'
$workspace=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '../..')).Path
$spatialProject=Join-Path $workspace 'env/spatial'
$planarProject=Join-Path $workspace 'env/planar'
if (-not (Test-Path -LiteralPath $JuliaPath -PathType Leaf)) { throw 'Julia was not found.' }
$additionalProcesses=if($Action -in @('plan','report')) { 1 } else { $Workers }
if (-not $AllowConcurrentRuns -and @(Get-Process -Name julia -ErrorAction SilentlyContinue).Count+$additionalProcesses -gt 2) {
    throw 'This would exceed two Julia processes. Use -AllowConcurrentRuns to allow concurrent runs.'
}
if ([string]::IsNullOrWhiteSpace($OutputDirectory)) {
    $OutputDirectory="output/ssmp-n5-$Mode"
    if ($Fresh -or $Action -eq 'checks') { $OutputDirectory+='-'+(Get-Date -Format 'yyyyMMdd-HHmmss-fff') }
}
$output=[IO.Path]::GetFullPath((Join-Path $workspace $OutputDirectory))
$outputRoot=[IO.Path]::GetFullPath((Join-Path $workspace 'output'))+[IO.Path]::DirectorySeparatorChar
if (-not $output.StartsWith($outputRoot,[StringComparison]::OrdinalIgnoreCase)) { throw 'Output must be under workspace/output.' }
New-Item -ItemType Directory -Force -Path $output | Out-Null
if ($Fresh -and (Test-Path -LiteralPath (Join-Path $output 'run.toml'))) { throw 'Use a new directory for a fresh run.' }
$lock=[IO.File]::Open((Join-Path $output 'run.lock'),[IO.FileMode]::OpenOrCreate,[IO.FileAccess]::ReadWrite,[IO.FileShare]::None)
$graphSelection=$Graphs -join ','
$common=@("--mode=$Mode","--graphs=$graphSelection","--workers=$Workers","--output=$output","--precision=$Precision","--max-boxes=$MaxBoxes",("--resume="+(-not $Fresh).ToString().ToLowerInvariant()))
$savedEnvironment=@{}
$children=@()
$failure=$false
$interrupted=$true
$perWorkerMemory=[int][Math]::Floor($MemoryMiB/$Workers)

# Quote process arguments without interpreting graph6 or path characters as shell commands.
function Quote-RunnerArgument([string]$Value) { return '"'+(($Value -replace '(\\*)"','$1$1\"') -replace '(\\+)$','$1$1')+'"' }

# Drain closed-line asynchronous stdout and stderr reads into the attached console and log.
function Drain-RunnerStream($Child,[string]$Name,[string]$Prefix) {
    while($null -ne $Child[$Name] -and $Child[$Name].IsCompleted) {
        $line=$Child[$Name].GetAwaiter().GetResult()
        if($null -eq $line) { $Child[$Name]=$null;break }
        $text="[$($Child.Engine):$($Child.Slot)] $Prefix$line"
        Write-Host $text
        $Child.Log.WriteLine($text)
        $Child.Log.Flush()
        $stream=if($Name -eq 'OutTask') { $Child.Process.StandardOutput } else { $Child.Process.StandardError }
        $Child[$Name]=$stream.ReadLineAsync()
    }
}

# Decode finite scientific-notation timestamps from atomic worker records.
function Read-RunnerActive([string]$Path) {
    if(-not (Test-Path -LiteralPath $Path)) { return $null }
    try { $text=[IO.File]::ReadAllText($Path) } catch [IO.IOException] { return $null }
    $timestamp=[regex]::Match($text,'(?m)^started = ([0-9.eE+-]+)\s*$')
    $phase=[regex]::Match($text,'(?m)^phase = "([^"]+)"').Groups[1].Value
    if(-not $timestamp.Success) { return $null }
    $started=[double]::Parse($timestamp.Groups[1].Value,[Globalization.CultureInfo]::InvariantCulture)
    if([double]::IsNaN($started) -or [double]::IsInfinity($started) -or $started -le 0) { throw 'Invalid worker timestamp.' }
    return @{ Started=$started;Phase=$phase;Case=[regex]::Match($text,'(?m)^case = "([^"]+)"').Groups[1].Value }
}

try {
    foreach($name in @('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')) {
        $savedEnvironment[$name]=[Environment]::GetEnvironmentVariable($name,'Process')
        [Environment]::SetEnvironmentVariable($name,'1','Process')
    }
    if($Action -eq 'report') {
        & $JuliaPath --startup-file=no --threads=1,0 "--project=$spatialProject" (Join-Path $PSScriptRoot 'prepare.jl') @common --action=report
        $interrupted=$false
    } else {
        if($Action -eq 'checks') {
            & $JuliaPath --startup-file=no --threads=1,0 "--project=$spatialProject" (Join-Path $PSScriptRoot 'prepare.jl') @common --action=checks
            if($LASTEXITCODE -ne 0) { throw 'Planning checks failed.' }
        }
        & $JuliaPath --startup-file=no --threads=1,0 "--project=$spatialProject" (Join-Path $PSScriptRoot 'prepare.jl') @common --action=plan
        if($LASTEXITCODE -ne 0) { throw 'Preparation failed.' }
        if($Action -ne 'plan') {
            $stop=Join-Path $output 'stop.request'
            if(Test-Path -LiteralPath $stop) { Remove-Item -LiteralPath $stop }
            $engines=if($Mode -eq 'both') { @('planar','spatial') } else { @($Mode) }
            $waves=[Collections.Generic.List[object]]::new()
            if($Mode -eq 'both' -and $Workers -eq 1) {
                $waves.Add(@('planar'))
                $waves.Add(@('spatial'))
            } else { $waves.Add($engines) }
            foreach($wave in $waves) {
                $children=@()
                foreach($engine in $wave) {
                    $slots=if($Mode -eq 'both' -and $Workers -eq 2) { if($engine -eq 'planar') { @(1) } else { @(2) } } else { @(1..$Workers) }
                    foreach($slot in $slots) {
                        $activePath=Join-Path $output "active-$engine-$slot.toml"
                        if(Test-Path -LiteralPath $activePath) { Remove-Item -LiteralPath $activePath }
                        $interruptionPath=Join-Path $output "interruption-$engine-$slot.txt"
                        if(Test-Path -LiteralPath $interruptionPath) { Remove-Item -LiteralPath $interruptionPath }
                        $project=if($engine -eq 'planar') { $planarProject } else { $spatialProject }
                        $info=[Diagnostics.ProcessStartInfo]::new()
                        $info.FileName=$JuliaPath
                        $workerArgs=@('--startup-file=no','--compiled-modules=existing','--depwarn=error','--threads=1,0','--gcthreads=1','--heap-size-hint=768M',"--project=$project",(Join-Path $PSScriptRoot 'worker.jl'))+$common+@("--engine=$engine","--slot=$slot",("--action="+$(if($Action -eq 'checks'){'checks'}else{'run'})))
                        $info.Arguments=($workerArgs | ForEach-Object { Quote-RunnerArgument $_ }) -join ' '
                        $info.WorkingDirectory=$workspace
                        $info.UseShellExecute=$false
                        $info.CreateNoWindow=$true
                        $info.RedirectStandardOutput=$true
                        $info.RedirectStandardError=$true
                        $info.EnvironmentVariables['SSMP_MEMORY_MIB']=[string]$perWorkerMemory
                        $process=[Diagnostics.Process]::new()
                        $process.StartInfo=$info
                        $child=@{Process=$process;Engine=$engine;Slot=$slot;Log=[IO.StreamWriter]::new((Join-Path $output "worker-$engine-$slot.log"),$true);OutTask=$null;ErrTask=$null;Finished=$false;Started=$false;Launch=[DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()/1000.0;LastHeartbeat=0.0;StopReason=''}
                        $children+=$child
                        if(-not $process.Start()) { throw 'Failed to start Julia worker.' }
                        $child.Started=$true
                        $child.OutTask=$process.StandardOutput.ReadLineAsync()
                        $child.ErrTask=$process.StandardError.ReadLineAsync()
                    }
                }
                Write-Host "Mode=$Mode; workers=$($children.Count); total RAM budget=$MemoryMiB MiB. Logs remain in this console."
                while(@($children | Where-Object { -not $_.Finished }).Count -gt 0) {
                    foreach($child in $children) {
                        Drain-RunnerStream $child 'OutTask' ''
                        Drain-RunnerStream $child 'ErrTask' 'stderr: '
                        $process=$child.Process
                        if($process.HasExited) {
                            if($null -eq $child.OutTask -and $null -eq $child.ErrTask -and -not $child.Finished) {
                                $child.Finished=$true
                                if($process.ExitCode -ne 0) {
                                    $failure=$true
                                    if([string]::IsNullOrEmpty($child.StopReason)) {
                                        [IO.File]::WriteAllText((Join-Path $output "interruption-$($child.Engine)-$($child.Slot).txt"),"worker_exit_$($process.ExitCode)")
                                    }
                                }
                                Write-Host "[$($child.Engine):$($child.Slot)] exited=$($process.ExitCode)"
                            }
                            continue
                        }
                        $active=Read-RunnerActive (Join-Path $output "active-$($child.Engine)-$($child.Slot).toml")
                        $now=[DateTimeOffset]::UtcNow.ToUnixTimeMilliseconds()/1000.0
                        $elapsed=$now-$child.Launch
                        $limit=$StartupSeconds
                        if($null -ne $active) {
                            $elapsed=$now-$active.Started
                            $limit=if($active.Phase -eq 'loading_dependencies') { $StartupSeconds } else { $Seconds }
                        }
                        if($now-$child.LastHeartbeat -ge 10) {
                            $label=if($null -ne $active -and $active.Case) { $active.Case } else { 'dependencies' }
                            $phase=if($null -ne $active) { $active.Phase } else { 'starting' }
                            $message="[$($child.Engine):$($child.Slot)] $label elapsed=$([Math]::Round($elapsed,1)) s; phase=$phase"
                            Write-Host $message
                            $child.Log.WriteLine($message)
                            $child.Log.Flush()
                            $child.LastHeartbeat=$now
                        }
                        if((Test-Path -LiteralPath $stop) -or ($limit -gt 0 -and $elapsed -gt $limit)) {
                            $child.StopReason=if(Test-Path -LiteralPath $stop) { 'requested_stop' } else { 'time_limit' }
                            [IO.File]::WriteAllText((Join-Path $output "interruption-$($child.Engine)-$($child.Slot).txt"),$child.StopReason)
                            $process.Kill()
                            $failure=$true
                        }
                    }
                    Start-Sleep -Milliseconds 150
                }
                foreach($child in $children) { $child.Log.Dispose();$child.Process.Dispose() }
                $children=@()
            }
            if($Action -eq 'run') {
                & $JuliaPath --startup-file=no --threads=1,0 "--project=$spatialProject" (Join-Path $PSScriptRoot 'prepare.jl') @common --action=report
                if($LASTEXITCODE -ne 0) { $failure=$true }
            }
        }
        $interrupted=$false
        $global:LASTEXITCODE=if($failure){2}else{0}
    }
} finally {
    if($interrupted) { [IO.File]::WriteAllText((Join-Path $output 'stop.request'),'requested_stop') }
    foreach($child in $children) {
        if($child.Started -and -not $child.Process.HasExited) { $child.Process.Kill();$child.Process.WaitForExit() }
        $child.Log.Dispose()
        $child.Process.Dispose()
    }
    foreach($name in $savedEnvironment.Keys) { [Environment]::SetEnvironmentVariable($name,$savedEnvironment[$name],'Process') }
    $lock.Dispose()
}
if($failure) { throw 'SSMP run has unresolved required work; inspect summary.md.' }
