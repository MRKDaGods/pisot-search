# Cleanly stops the Windows Scheduled Task ("PisotPipelineWatchdog"),
# WSL2 watchdog.sh, worker.py, enum_q, and watch_status.py.
# All completed subtasks are already checkpointed on disk.

$TaskName = "PisotPipelineWatchdog"
$PipeDir = Split-Path -Parent $MyInvocation.MyCommand.Path

# End and unregister the scheduled task so it won't auto-revive
if (Get-ScheduledTask -TaskName $TaskName -ErrorAction SilentlyContinue) {
    Stop-ScheduledTask -TaskName $TaskName -ErrorAction SilentlyContinue
    Unregister-ScheduledTask -TaskName $TaskName -Confirm:$false -ErrorAction SilentlyContinue
    Write-Output "Stopped & unregistered Scheduled Task '$TaskName'."
}

# Stop WSL2 processes cleanly
& wsl -d Ubuntu -- bash /mnt/c/Users/Drew/pisot-trace-minus2/muse-resume/pipeline/stop_watchdog.sh
