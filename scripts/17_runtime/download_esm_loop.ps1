# Resumable download of the ESM-2 650M checkpoint through a throttled proxy.
#
# Long-lived connections were observed to be rate-limited on this network, while
# a fresh connection ran at full speed. This loop therefore reconnects every
# -PerConnectionSeconds, using curl's resume flag (-C -) until the exact byte
# count is present. No GPU is involved; the file is later loaded from the local
# torch hub cache so fair-esm never reaches the network.
param(
    [string]$Url = 'https://dl.fbaipublicfiles.com/fair-esm/models/esm2_t33_650M_UR50D.pt',
    [int64]$Total = 2604537549,
    [string]$Out = (Join-Path $env:USERPROFILE '.cache\torch\hub\checkpoints\esm2_t33_650M_UR50D.pt'),
    [string]$Proxy = 'http://127.0.0.1:8902',
    [int]$PerConnectionSeconds = 90
)
$ErrorActionPreference = 'Continue'
$dir = Split-Path $Out -Parent
if (-not (Test-Path $dir)) { New-Item -ItemType Directory -Path $dir | Out-Null }

$sw = [System.Diagnostics.Stopwatch]::StartNew()
$iter = 0
while ($true) {
    $cur = 0
    if (Test-Path $Out) { $cur = (Get-Item $Out).Length }
    if ($cur -ge $Total) { break }
    $iter++
    & curl.exe -s -S -L --proxy $Proxy -C - --max-time $PerConnectionSeconds -o $Out $Url
    $now = (Get-Item $Out).Length
    $pct = [math]::Round($now / $Total * 100, 2)
    $rate = [math]::Round($now / 1MB / [math]::Max($sw.Elapsed.TotalSeconds, 1), 2)
    Write-Output "iter $iter  MB $([math]::Round($now/1MB,1))  pct $pct%  avg $rate MB/s  elapsed $([math]::Round($sw.Elapsed.TotalMinutes,1))min"
}
$sw.Stop()
$final = (Get-Item $Out).Length
Write-Output "DONE bytes $final match $($final -eq $Total) in $([math]::Round($sw.Elapsed.TotalMinutes,1)) min"
