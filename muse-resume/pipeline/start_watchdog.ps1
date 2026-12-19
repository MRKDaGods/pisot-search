# Registers and starts a user-level Windows Scheduled Task ("PisotPipelineWatchdog")
# that keeps an active hidden wsl.exe session attached to watchdog.sh.
#
# Why this fixes WSL2 idle termination permanently:
#   - Runs outside MT Code / Antigravity's process tree (survives server restarts)
#   - Keeps an active wsl.exe client attached (prevents WSL2 vmIdleTimeout shutdown)
#   - Re-checks every 5 minutes with MultipleInstances=IgnoreNew (auto-revives after sleep/wake)
#   - Unlimited execution time (PT0S)
#
# Usage:
#   powershell -ExecutionPolicy Bypass -File start_watchdog.ps1                    # solo (all tasks)
#   powershell -ExecutionPolicy Bypass -File start_watchdog.ps1 -Shard "0,1/3"     # sharded with MUSE
#   powershell -ExecutionPolicy Bypass -File stop_watchdog.ps1                     # stop cleanly

param(
    [int]$Workers = 4,
    [int]$Window = 6,
    [string]$Shard = "all",
    [string]$CapsMode = "certified",
    [int]$SubTimeout = 120,
    [string]$NtfyTopic = "pisot-search",
    [int]$NtfyInterval = 300,
    [int]$TMin = 1,
    [int]$TMax = 17,
    [switch]$InterleaveT
)

$ErrorActionPreference = "Stop"
$TaskName = "PisotPipelineWatchdog"
$WslPipeDir = "/mnt/c/Users/Drew/pisot-trace-minus2/muse-resume/pipeline"

# Remove any previous stop flag and stale pipeline_done marker
$PipeDir = Split-Path -Parent $MyInvocation.MyCommand.Path
$StopFile = Join-Path $PipeDir "STOP_WATCHDOG"
if (Test-Path $StopFile) { Remove-Item $StopFile -Force }
$ProgFile = Join-Path $PipeDir "progress_pipeline.txt"
if ((Test-Path $ProgFile) -and (Select-String -Path $ProgFile -Pattern "pipeline_done" -Quiet)) {
    Set-Content -Path $ProgFile -Value "stage=starting"
}

$shardVal = if ($Shard -eq "all" -or $Shard -eq "none") { "" } else { $Shard }
$ntfyVal  = if ($NtfyTopic -eq "none") { "" } else { $NtfyTopic }

$interleaveVal = if ($InterleaveT) { "1" } else { "0" }
# Build environment-variable prefix for watchdog.sh (no spaces inside values)
$envArgs = "WORKERS=$Workers WINDOW=$Window SHARD=$shardVal CAPS_MODE=$CapsMode SUB_TIMEOUT=$SubTimeout NTFY_TOPIC=$ntfyVal NTFY_INTERVAL=$NtfyInterval T_MIN=$TMin T_MAX=$TMax INTERLEAVE_T=$interleaveVal"
$wslArgs = "-d Ubuntu -- env $envArgs bash $WslPipeDir/watchdog.sh"

$action = New-ScheduledTaskAction -Execute "wsl.exe" -Argument $wslArgs
$trigger = New-ScheduledTaskTrigger -Once -At (Get-Date).AddSeconds(5) `
    -RepetitionInterval (New-TimeSpan -Minutes 5)
$settings = New-ScheduledTaskSettingsSet `
    -AllowStartIfOnBatteries `
    -DontStopIfGoingOnBatteries `
    -ExecutionTimeLimit ([TimeSpan]::Zero) `
    -MultipleInstances IgnoreNew `
    -StartWhenAvailable

Register-ScheduledTask -TaskName $TaskName -Action $action -Trigger $trigger -Settings $settings -Force | Out-Null
Start-ScheduledTask -TaskName $TaskName
Write-Output "Started Scheduled Task '$TaskName' (workers=$Workers, shard='$Shard', ntfy='$NtfyTopic')."
Write-Output "Stop cleanly anytime with: powershell -ExecutionPolicy Bypass -File $PipeDir\stop_watchdog.ps1"
