# =====================================================================
# OpenAlex search: Mental health research in the Amazon and the Guianas
# Mirrors the refined PubMed query (geographic block AND mental health block)
#
# How to run (Windows PowerShell, from the folder containing this file):
#   $env:OPENALEX_API_KEY = "your-new-key"     # optional but recommended
#   powershell -ExecutionPolicy Bypass -File .\search_OpenAlex_MentalHealth_Amazon.ps1
#
# Optional: compare with your PubMed export (MEDLINE .txt) to flag overlap
#   powershell -ExecutionPolicy Bypass -File .\search_OpenAlex_MentalHealth_Amazon.ps1 -PubMedFile "C:\Users\...\pubmed-MentalHeal-set.txt"
#
# Outputs (in -OutDir, default: a dated folder next to this script):
#   OpenAlex_MentalHealth_Amazon_works.csv   one row per work, with block hits and in_pubmed flag
#   OpenAlex_MentalHealth_Amazon_all.ris     all works, for VOSviewer (File type: RIS)
#   OpenAlex_MentalHealth_Amazon_notPubMed.ris  works not in your PubMed set
#   search_log.txt                        query strings and counts per block
# =====================================================================
param(
    [string]$OutDir = "",
    [string]$PubMedFile = "",
    [string]$Mailto = ""          # optional: your e-mail for OpenAlex's polite pool
)

$ErrorActionPreference = "Stop"
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12
if ($OutDir -eq "") {
    $here = Split-Path -Parent $MyInvocation.MyCommand.Path
    $OutDir = Join-Path $here ("OpenAlex_MentalHealth_Amazon_" + (Get-Date -Format "yyyy-MM-dd"))
}
New-Item -ItemType Directory -Force -Path $OutDir | Out-Null
$utf8 = New-Object System.Text.UTF8Encoding($false)
$log = New-Object System.Collections.Generic.List[string]
function Log($s) { Write-Host $s; $log.Add($s) }

# ---------------------------------------------------------------------
# 1. Query blocks. Each block is a list of OR-strings; the strings of a
#    block are combined with AND (repeated title_and_abstract.search
#    filters). Every block is ANDed with the geographic string.
#    Note: OpenAlex stems words (zoonosis ~ zoonoses) and has no wildcard,
#    and no MeSH; commas are not allowed inside a search string.
# ---------------------------------------------------------------------
$GEO = '"amazon" OR amazonia OR amazonian OR "guiana shield" OR "guyana shield" OR guianas OR "french guiana" OR "french guyana" OR guyane OR suriname OR surinam OR guyana OR amapa OR roraima OR rondonia OR "acre state" OR "state of acre" OR "para state" OR "state of para" OR "amazonas state" OR "state of amazonas" OR manaus OR belem OR macapa OR "porto velho" OR santarem OR oiapoque OR oyapock OR maroni OR paramaribo OR yanomami OR iquitos OR pucallpa OR "puerto maldonado" OR "madre de dios" OR ucayali OR putumayo OR guainia OR vaupes OR caqueta OR guaviare OR sucumbios OR "morona santiago" OR "zamora chinchipe" OR riberalta OR "delta amacuro"'

$BLOCKS = [ordered]@{
    "1_mental_disorders" = @(
        '"mental health" OR "mental disorder" OR "mental disorders" OR "mental illness" OR psychiatric OR psychiatry OR depression OR depressive OR anxiety OR "post-traumatic" OR posttraumatic OR ptsd OR psychosis OR psychotic OR schizophrenia OR bipolar'
    )
    "2_suicide_substance" = @(
        'suicide OR suicidal OR "self-harm" OR "suicide attempt" OR alcoholism OR "alcohol use" OR "substance use" OR "drug use" OR addiction OR "crack cocaine" OR cocaine OR cannabis OR "harmful drinking"'
    )
    "3_psychosocial" = @(
        '"psychological distress" OR "psychological stress" OR psychosocial OR "mental well-being" OR "emotional well-being" OR "common mental disorders" OR trauma OR violence',
        'people OR population OR patients OR adults OR children OR adolescents OR women OR community OR communities OR indigenous'
    )
    "4_neurodevelopment_cognition" = @(
        'autism OR "autism spectrum" OR adhd OR "attention deficit" OR "neurodevelopmental" OR "intellectual disability" OR dementia OR "cognitive impairment" OR "neuropsychological"'
    )
    "5_ayahuasca_psychedelics" = @(
        'ayahuasca OR dimethyltryptamine OR psychedelic OR psychedelics OR "santo daime" OR "uniao do vegetal"'
    )
}

# Post-filter for non-geographic "Amazon" (company, cloud, crowdsourcing)
$EXCLUDE = '(?i)mechanical turk|\bmturk\b|amazon web services|\baws\b|amazon\.com|\balexa\b|\bkindle\b|amazon (prime|echo|review)'

# ---------------------------------------------------------------------
# 2. Helpers
# ---------------------------------------------------------------------
$base = "https://api.openalex.org/works"
$select = "id,doi,ids,title,publication_year,type,language,authorships,primary_location,abstract_inverted_index,keywords,primary_topic,cited_by_count"
$key = $env:OPENALEX_API_KEY

function Get-Abstract($inv) {
    if ($null -eq $inv) { return "" }
    $pos = @{}
    foreach ($word in $inv.Keys) { foreach ($i in $inv[$word]) { $pos[[int]$i] = $word } }
    if ($pos.Count -eq 0) { return "" }
    $max = ($pos.Keys | Measure-Object -Maximum).Maximum
    $words = for ($i = 0; $i -le $max; $i++) { if ($pos.ContainsKey($i)) { $pos[$i] } }
    return ($words -join " ")
}

function Get-Url($filters, $cursor) {
    $f = ($filters | ForEach-Object { "title_and_abstract.search:" + $_ }) -join ","
    $f = $f + ",is_paratext:false"
    $u = $base + "?filter=" + [uri]::EscapeDataString($f) + "&select=" + $select + "&per-page=200&cursor=" + [uri]::EscapeDataString($cursor)
    if ($key) { $u += "&api_key=" + $key }
    if ($Mailto) { $u += "&mailto=" + [uri]::EscapeDataString($Mailto) }
    return $u
}

# JSON parsing that tolerates keys differing only in case (abstract index)
if ($PSVersionTable.PSVersion.Major -lt 6) {
    Add-Type -AssemblyName System.Web.Extensions
    $ser = New-Object System.Web.Script.Serialization.JavaScriptSerializer
    $ser.MaxJsonLength = [int]::MaxValue
}
function Parse-Json($txt) {
    if ($PSVersionTable.PSVersion.Major -lt 6) { return $ser.DeserializeObject($txt) }
    return ($txt | ConvertFrom-Json -AsHashtable)
}
function G($d, $k) {
    if ($null -eq $d) { return $null }
    if ($d.ContainsKey($k)) { return $d[$k] }
    return $null
}

function Invoke-OA($url) {
    for ($try = 1; $try -le 5; $try++) {
        try {
            $resp = Invoke-WebRequest -Uri $url -Method Get -UseBasicParsing -TimeoutSec 120
            $txt = [Text.Encoding]::UTF8.GetString($resp.RawContentStream.ToArray())
            return (Parse-Json $txt)
        }
        catch {
            Write-Host ("  retry " + $try + ": " + $_.Exception.Message)
            Start-Sleep -Seconds (3 * $try)
        }
    }
    throw "OpenAlex request failed 5 times: $url"
}

# ---------------------------------------------------------------------
# 3. Run each block with cursor paging and merge
# ---------------------------------------------------------------------
$works = @{}      # openalex id -> record
$hits = @{}       # openalex id -> list of blocks
Log ("OpenAlex mental health Amazon search  " + (Get-Date -Format "yyyy-MM-dd HH:mm"))
Log ("GEO: " + $GEO)
foreach ($name in $BLOCKS.Keys) {
    $filters = @($GEO) + $BLOCKS[$name]
    Log ""
    Log ("Block " + $name + ": " + ($BLOCKS[$name] -join "  AND  "))
    $cursor = "*"; $n = 0; $total = $null
    do {
        $r = Invoke-OA (Get-Url $filters $cursor)
        $meta = G $r "meta"
        if ($null -eq $total) { $total = G $meta "count"; Log ("  OpenAlex count: " + $total) }
        $res = @(G $r "results" | Where-Object { $null -ne $_ })
        foreach ($w in $res) {
            $id = G $w "id"
            if (-not $works.ContainsKey($id)) { $works[$id] = $w; $hits[$id] = New-Object System.Collections.Generic.List[string] }
            $hits[$id].Add($name); $n++
        }
        $cursor = G $meta "next_cursor"
        Start-Sleep -Milliseconds 150
    } while ($cursor -and $res.Count -gt 0)
    Log ("  retrieved: " + $n)
}
Log ""
Log ("Unique works before exclusions: " + $works.Count)

# ---------------------------------------------------------------------
# 4. PubMed overlap (optional)
# ---------------------------------------------------------------------
$pmids = @{}
if ($PubMedFile -and (Test-Path $PubMedFile)) {
    Get-Content -Path $PubMedFile -Encoding UTF8 | ForEach-Object {
        if ($_ -match '^PMID-\s*(\d+)') { $pmids[$matches[1]] = $true }
    }
    Log ("PubMed PMIDs read: " + $pmids.Count)
}

# ---------------------------------------------------------------------
# 5. Build rows, apply exclusions, write CSV and RIS
# ---------------------------------------------------------------------
$rows = New-Object System.Collections.Generic.List[object]
$risAll = New-Object System.Collections.Generic.List[string]
$risNew = New-Object System.Collections.Generic.List[string]
$excluded = 0

function To-RisName($n) {
    # "Mathieu Nacher" -> "Nacher, M." ; keeps compound surnames only partly (OpenAlex limitation)
    $n = ($n -replace '\s+', ' ').Trim()
    $parts = $n.Split(' ')
    if ($parts.Count -lt 2) { return $n }
    $last = $parts[$parts.Count - 1]
    $ini = ($parts[0..($parts.Count - 2)] | ForEach-Object { $_.Substring(0, 1) + "." }) -join " "
    return ($last + ", " + $ini)
}

foreach ($id in $works.Keys) {
    $w = $works[$id]
    $title = [string](G $w "title")
    $abs = Get-Abstract (G $w "abstract_inverted_index")
    if (($title + " " + $abs) -match $EXCLUDE -and ($title + " " + $abs) -notmatch '(?i)amazonia|amazonian|amazon (basin|rainforest|forest|region|river)') { $excluded++; continue }
    $pmid = ""
    $wid = G $w "ids"
    if (G $wid "pmid") { $pmid = ([string](G $wid "pmid")) -replace '.*/', '' }
    $inPub = if ($pmid -and $pmids.ContainsKey($pmid)) { "yes" } elseif ($pmids.Count -gt 0) { "no" } else { "" }
    $authors = @(); $countries = @()
    foreach ($a in @(G $w "authorships")) {
        $au = G $a "author"; $nm = G $au "display_name"
        if ($nm) { $authors += $nm }
        foreach ($c in @(G $a "countries")) { if ($c -and ($countries -notcontains $c)) { $countries += $c } }
    }
    $journal = ""
    $src = G (G $w "primary_location") "source"
    if ($src) { $journal = [string](G $src "display_name") }
    $kws = @(); foreach ($k in @(G $w "keywords")) { $kn = G $k "display_name"; if ($kn) { $kws += $kn } }
    $topic = ""; $pt = G $w "primary_topic"; if ($pt) { $topic = [string](G $pt "display_name") }
    $doi = ([string](G $w "doi")) -replace '^https://doi.org/', ''
    $rows.Add([pscustomobject]@{
        openalex_id = ($id -replace '.*/', ''); doi = $doi; pmid = $pmid; in_pubmed = $inPub
        year = (G $w "publication_year"); type = (G $w "type"); language = (G $w "language")
        title = $title; journal = $journal; authors = ($authors -join "; ")
        author_countries = ($countries -join "; "); keywords = ($kws -join "; "); primary_topic = $topic
        cited_by = (G $w "cited_by_count"); blocks = ($hits[$id] -join "; "); abstract = $abs
    })
    $r = New-Object System.Collections.Generic.List[string]
    $r.Add("TY  - JOUR")
    $r.Add("TI  - " + $title)
    foreach ($a in $authors) { $r.Add("AU  - " + (To-RisName $a)) }
    if (G $w "publication_year") { $r.Add("PY  - " + (G $w "publication_year")) }
    if ($journal) { $r.Add("T2  - " + $journal) }
    if ($abs) { $r.Add("AB  - " + $abs) }
    foreach ($k in $kws) { $r.Add("KW  - " + $k) }
    if ($doi) { $r.Add("DO  - " + $doi) }
    if ($pmid) { $r.Add("AN  - PMID:" + $pmid) }
    $r.Add("UR  - " + $id)
    $r.Add("ER  - ")
    $r.Add("")
    $risAll.AddRange($r)
    if ($inPub -ne "yes") { $risNew.AddRange($r) }
}

$csvPath = Join-Path $OutDir "OpenAlex_MentalHealth_Amazon_works.csv"
$rows | Sort-Object year | Export-Csv -Path $csvPath -NoTypeInformation -Encoding UTF8
[IO.File]::WriteAllLines((Join-Path $OutDir "OpenAlex_MentalHealth_Amazon_all.ris"), $risAll, $utf8)
[IO.File]::WriteAllLines((Join-Path $OutDir "OpenAlex_MentalHealth_Amazon_notPubMed.ris"), $risNew, $utf8)

Log ("Excluded (Amazon as company / cloud / crowdsourcing): " + $excluded)
Log ("Final unique works: " + $rows.Count)
if ($pmids.Count -gt 0) {
    $y = ($rows | Where-Object { $_.in_pubmed -eq "yes" }).Count
    Log ("  also in your PubMed set: " + $y + "   OpenAlex only: " + ($rows.Count - $y))
}
foreach ($name in $BLOCKS.Keys) { Log ("  block " + $name + ": " + ($rows | Where-Object { $_.blocks -like "*$name*" }).Count) }
[IO.File]::WriteAllLines((Join-Path $OutDir "search_log.txt"), $log, $utf8)
Log ""
Log ("Done. Files in: " + $OutDir)
