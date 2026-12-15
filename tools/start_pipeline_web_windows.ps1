$ErrorActionPreference = 'Stop'
$project = Split-Path -Parent $PSScriptRoot
$url = 'http://127.0.0.1:8080'

function Get-DpppHealth {
    try {
        Invoke-RestMethod -Uri "$url/api/health" -TimeoutSec 2
    }
    catch {
        return $null
    }
}

try {
    $wsl = Get-Command wsl.exe -ErrorAction SilentlyContinue
    if (-not $wsl) {
        throw 'WSL is required. Install it with wsl --install, then install Conda inside the Linux distribution.'
    }
    $linuxProject = (& $wsl.Source --exec wslpath -a $project | Select-Object -Last 1)
    if ($LASTEXITCODE -ne 0 -or -not $linuxProject) {
        throw 'WSL could not open this project. Check that its default Linux distribution is installed.'
    }
    $linuxProject = $linuxProject.Trim()
    $health = Get-DpppHealth
    if ($health) {
        if (-not $health.ok -or $health.project_root -cne $linuxProject) {
            throw "Port 8080 is already used by a different service or DPPP checkout."
        }
        Start-Process $url
        exit 0
    }

    Write-Host '[INFO] Starting DPPP in WSL. Keep this window open while running jobs.'
    $start = New-Object System.Diagnostics.ProcessStartInfo
    $start.FileName = $wsl.Source
    $start.Arguments = '--cd "{0}" bash -ic "bash start_pipeline_web.sh"' -f $linuxProject
    $start.UseShellExecute = $false
    $server = [System.Diagnostics.Process]::Start($start)
    $deadline = (Get-Date).AddMinutes(30)
    while (-not $server.HasExited -and (Get-Date) -lt $deadline) {
        $health = Get-DpppHealth
        if ($health.ok -and $health.project_root -ceq $linuxProject) {
            Start-Process $url
            break
        }
        Start-Sleep -Milliseconds 750
    }
    if (-not $server.HasExited -and (Get-Date) -ge $deadline) {
        Write-Warning "DPPP is still starting. Open $url once the server reports that it is ready."
    }
    $server.WaitForExit()
    exit $server.ExitCode
}
catch {
    Write-Host "[ERROR] $($_.Exception.Message)" -ForegroundColor Red
    exit 1
}
