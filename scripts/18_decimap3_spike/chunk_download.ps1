# 分块串行下载器：显式 Range，逐片下载、独立重试、断点续传、最后合并
# 用法: pwsh chunk_download.ps1 -Url <url> -Out <file> [-ChunkMB 8] [-Proxy http://127.0.0.1:8902]
param(
    [Parameter(Mandatory=$true)][string]$Url,
    [Parameter(Mandatory=$true)][string]$Out,
    [int]$ChunkMB = 8,
    [string]$Proxy = "http://127.0.0.1:8902",
    [int]$MaxTry = 6
)
$ErrorActionPreference = "Stop"
$dir = Split-Path -Parent $Out
$partDir = Join-Path $dir ("parts_" + (Split-Path -Leaf $Out))
New-Item -ItemType Directory -Force -Path $partDir | Out-Null

# 总大小（HEAD/Range 探测）
$probe = curl.exe -sS --ssl-no-revoke --proxy $Proxy --max-time 60 -D - -o NUL -H "Range: bytes=0-0" $Url
$cr = ($probe | Select-String -Pattern 'Content-Range:').ToString()
$total = [int64]($cr -replace '.*/','')
$chunk = [int64]$ChunkMB * 1024 * 1024
$nPart = [math]::Ceiling($total / $chunk)
Write-Output ("总大小 {0:N1} MB, 分片 {1} 个 (每片 {2} MB)" -f ($total/1MB), $nPart, $ChunkMB)

function Get-Part($i) {
    $start = [int64]$i * $chunk
    $end = [math]::Min($start + $chunk - 1, $total - 1)
    $expect = $end - $start + 1
    $pf = Join-Path $partDir ("part_{0:00000}" -f $i)
    if (Test-Path $pf) {
        if ((Get-Item $pf).Length -eq $expect) { return $true }
        Remove-Item $pf -Force
    }
    $range = "$start-$end"
    for ($t = 1; $t -le $MaxTry; $t++) {
        curl.exe -sS --ssl-no-revoke --proxy $Proxy --max-time 300 -r $range -o $pf $Url | Out-Null
        if ((Test-Path $pf) -and (Get-Item $pf).Length -eq $expect) { return $true }
        if (Test-Path $pf) { Remove-Item $pf -Force }
        Write-Output ("  分片 {0} 第 {1} 次失败，重试..." -f $i, $t)
        Start-Sleep -Seconds 2
    }
    return $false
}

$sw = [System.Diagnostics.Stopwatch]::StartNew()
$failed = @()
for ($i = 0; $i -lt $nPart; $i++) {
    if (Get-Part $i) {
        if (($i % 10) -eq 0 -or $i -eq ($nPart - 1)) {
            $done = [math]::Round(100 * ($i + 1) / $nPart, 1)
            Write-Output ("分片 {0}/{1} 完成 ({2}%) 已用 {3:N0}s" -f ($i+1), $nPart, $done, $sw.Elapsed.TotalSeconds)
        }
    } else { $failed += $i }
}

if ($failed.Count -gt 0) {
    Write-Output ("失败分片: " + ($failed -join ',')); exit 1
}

# 合并
if (Test-Path $Out) { Remove-Item $Out -Force }
$outStream = [System.IO.File]::Create($Out)
try {
    for ($i = 0; $i -lt $nPart; $i++) {
        $pf = Join-Path $partDir ("part_{0:00000}" -f $i)
        $bytes = [System.IO.File]::ReadAllBytes($pf)
        $outStream.Write($bytes, 0, $bytes.Length)
    }
} finally { $outStream.Close() }
$final = (Get-Item $Out).Length
Write-Output ("合并完成，最终大小 {0} (期望 {1}) 匹配={2}" -f $final, $total, ($final -eq $total))
if ($final -eq $total) { Remove-Item -Recurse -Force $partDir }
