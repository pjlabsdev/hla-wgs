#!/bin/bash
# hla-wgs Start: double-click (macOS: .command opens in Terminal) or run `bash hla-wgs-start.command`.
# Asks for the input file; drag the file into the window (Terminal inserts its path) or type the path.
# Sets up the IPD-IMGT/HLA reference once if it is missing, runs hla-wgs with an animated progress
# display and shows the result. Long reads (PacBio HiFi): HLA_WGS_LONG=1 or the argument --long.
set -u
# a UTF-8 character set for the display; macOS has en_US.UTF-8, Linux systems mostly C.UTF-8
case "${LC_ALL:-${LC_CTYPE:-${LANG:-}}}" in
  *UTF-8*|*utf8*) ;;
  *) if [ "$(uname -s)" = Darwin ]; then export LC_CTYPE=en_US.UTF-8; else export LC_CTYPE=C.UTF-8; fi ;;
esac

# release the shipped repeat mask belongs to; HLA_WGS_RELEASE selects another one
BASE_REL="3.66"
FREQ_URL="https://raw.githubusercontent.com/pjlabsdev/hla-wgs/main/data/freq_1000g_2field.json"
MASK_URL="https://raw.githubusercontent.com/pjlabsdev/hla-wgs/main/data/panel_mask_3.66_v3.bed"
HERE="$(cd "$(dirname "$0")" && pwd)"

# language: HLA_WGS_LANG=de|en wins, otherwise German on a German system, otherwise English
case "${HLA_WGS_LANG:-}" in
  de*) DE=1 ;;
  en*) DE=0 ;;
  *) case "${LC_ALL:-${LC_MESSAGES:-${LANG:-}}}" in
       de*) DE=1 ;;
       *) if [ "$(defaults read -g AppleLocale 2>/dev/null | cut -c1-2)" = "de" ]; then DE=1; else DE=0; fi ;;
     esac ;;
esac
tr_() { if [ "$DE" = 1 ]; then printf '%s' "$1"; else printf '%s' "$2"; fi; }

# ── display (PJ Labs: gold accent, no bold) ──────────────────────────────────
TTY=0; [ -t 1 ] && TTY=1
if [ "$TTY" = 1 ] && [ -z "${NO_COLOR:-}" ]; then
  RST=$'\e[0m'; ACC=$'\e[38;5;178m'; OK=$'\e[38;5;71m'; ERR=$'\e[38;5;167m'; MUT=$'\e[38;5;244m'; FNT=$'\e[38;5;238m'
else
  RST=""; ACC=""; OK=""; ERR=""; MUT=""; FNT=""
fi
W=64
FRAMES=(⠋ ⠙ ⠹ ⠸ ⠼ ⠴ ⠦ ⠧ ⠇ ⠏)
PID=""
rep() { local o="" i=0; while [ "$i" -lt "$2" ]; do o="$o$1"; i=$((i + 1)); done; printf '%s' "$o"; }
cursor() { [ "$TTY" = 1 ] && printf '\e[?25%s' "$1"; }
title() { [ "$TTY" = 1 ] && printf '\e]0;%s\a' "$1"; }
now() { perl -MTime::HiRes=time -e 'printf "%.3f", time' 2>/dev/null || date +%s; }
secs() { awk -v a="$1" -v b="$(now)" 'BEGIN { printf "%.1fs", b - a }'; }
row() {  # row INDENT LEFT RIGHT [COLOUR_LEFT] [COLOUR_RIGHT]
  local gap=$((W - $1 - ${#2} - ${#3})); [ "$gap" -lt 1 ] && gap=1
  printf '%s%s%s%s%s%s%s%s\n' "$(rep ' ' "$1")" "${4:-}" "$2" "$RST" "$(rep ' ' "$gap")" "${5:-$MUT}" "$3" "$RST"
}
divider() { printf '  %s%s%s\n' "$FNT" "$(rep ─ $((W - 2)))" "$RST"; }
result() {  # result ok|fail LABEL DETAIL TIME
  local sym="✓" col="$OK" l="$2"; [ "$1" = fail ] && sym="✗" && col="$ERR"
  [ -n "$3" ] && l="$l  $3"
  local gap=$((W - 6 - ${#l} - ${#4})); [ "$gap" -lt 1 ] && gap=1
  local text="$2"; [ -n "$3" ] && text="$text  $MUT$3$RST"; [ "$1" = fail ] && text="$ERR$2${3:+  $3}$RST"
  printf '    %s%s%s %s%s%s%s%s\n' "$col" "$sym" "$RST" "$text" "$(rep ' ' "$gap")" "$MUT" "$4" "$RST"
}
spin() { [ "$TTY" = 1 ] && printf '\r\e[2K    %s%s%s %s' "$ACC" "${FRAMES[$(($1 % 10))]}" "$RST" "$2"; }
clearline() { [ "$TTY" = 1 ] && printf '\r\e[2K'; }
bar() {  # bar DONE TOTAL WIDTH
  local n=0; [ "$2" -gt 0 ] && n=$(($1 * $3 / $2)); [ "$n" -gt "$3" ] && n=$3
  printf '%s%s%s%s%s' "$ACC" "$(rep ━ "$n")" "$FNT" "$(rep ━ $(($3 - n)))" "$RST"
}
group() { local sep=","; [ "$DE" = 1 ] && sep="."; printf '%s' "$1" | perl -pe "1 while s/^(\\d+)(\\d{3})/\$1$sep\$2/"; }
ask() { printf '\n  %s\n  %s>%s ' "$(tr_ "$1" "$2")" "$ACC" "$RST"; }
finish() { cursor h; printf '\n'; printf '  %s%s%s' "$MUT" "$(tr_ "Enter zum Schließen" "Press Enter to close")" "$RST"; read -r _; exit "${1:-0}"; }
trap 'cursor h' EXIT
trap 'cursor h; [ -n "$PID" ] && kill "$PID" 2>/dev/null; exit 130' INT TERM HUP

# runs a command in the background with a spinner: step LABEL COMMAND …  (sets T0 for the result line)
step() {
  local label=$1; shift
  T0=$(now)
  if [ "$TTY" = 1 ]; then
    "$@" >"$WORKLOG" 2>&1 & PID=$!; local i=0
    cursor l
    while kill -0 "$PID" 2>/dev/null; do spin "$i" "$label"; i=$((i + 1)); sleep 0.08; done
    wait "$PID"; local rc=$?; PID=""; clearline; return $rc
  else
    "$@" >"$WORKLOG" 2>&1
  fi
}

# HTTP with curl, or wget where curl is missing (a fresh Linux system often has only wget):
# http URL OUT [SECONDS] [HEADER]; OUT - writes to stdout
http() {
  local url="$1" out="$2" t="${3:-}" h="${4:-}"
  if command -v curl >/dev/null 2>&1; then
    curl -fsSL ${t:+--max-time "$t"} ${h:+-H "$h"} -o "$out" "$url"
  elif command -v wget >/dev/null 2>&1; then
    wget -q ${t:+-T "$t" -t 1} ${h:+--header="$h"} -O "$out" "$url" || { [ "$out" != - ] && rm -f "$out"; return 1; }
  else
    return 1
  fi
}
have_http() { command -v curl >/dev/null 2>&1 || command -v wget >/dev/null 2>&1; }
# size in bytes announced by the server (0 when unknown)
http_size() {
  if command -v curl >/dev/null 2>&1; then
    curl -fsSLI "$1" 2>/dev/null
  else
    wget -q -S --spider "$1" 2>&1
  fi | awk 'tolower($1)=="content-length:"{v=$2} END{gsub("\r","",v); print v+0}'
}
# unpack a ZIP with unzip, or with hla-wgs itself where unzip is missing
unzip_to() {
  if command -v unzip >/dev/null 2>&1; then
    unzip -o -q "$1" -d "$2"
  elif [ -n "${BIN:-}" ]; then
    "$BIN" unzip "$1" "$2"
  else
    return 1
  fi
}

# download with progress bar: download URL TARGET
download() {
  T0=$(now)
  if [ "$TTY" = 1 ]; then
    local total; total=$(http_size "$1")
    http "$1" "$2" 2>/dev/null & PID=$!; local i=0 size
    cursor l
    while kill -0 "$PID" 2>/dev/null; do
      size=$(stat -f %z "$2" 2>/dev/null || stat -c %s "$2" 2>/dev/null || echo 0)
      if [ "${total:-0}" -gt 0 ]; then
        spin "$i" "Download  $(bar "$size" "$total" 24)  $MUT$(awk -v s="$size" -v t="$total" 'BEGIN{printf "%5.1f / %.1f MB", s/1048576, t/1048576}')$RST"
      else
        spin "$i" "Download  $MUT$(awk -v s="$size" 'BEGIN{printf "%.1f MB", s/1048576}')$RST"
      fi
      i=$((i + 1)); sleep 0.1
    done
    wait "$PID"; local rc=$?; PID=""; clearline; return $rc
  else
    http "$1" "$2"
  fi
}

# a path as dragged into Terminal: quotes or backslash escapes, trailing space
clean() {
  local p="$1"
  p="${p#"${p%%[![:space:]]*}"}"; p="${p%"${p##*[![:space:]]}"}"
  case "$p" in \'*\') p="${p#\'}"; p="${p%\'}" ;; \"*\") p="${p#\"}"; p="${p%\"}" ;; *) p="$(printf '%s' "$p" | sed 's/\\\(.\)/\1/g')" ;; esac
  case "$p" in "~/"*) p="$HOME/${p#\~/}" ;; esac
  printf '%s' "$p"
}

askpath() {  # $1 de, $2 en, $3 allow empty
  local p
  while true; do
    ask "$1" "$2"; IFS= read -r p || finish 1
    p="$(clean "$p")"
    if [ -z "$p" ] && [ "${3:-}" = empty ]; then REPLY_PATH=""; return; fi
    if [ -f "$p" ]; then REPLY_PATH="$p"; return; fi
    printf '  %s%s %s%s\n' "$ERR" "$(tr_ "Datei nicht gefunden:" "File not found:")" "$p" "$RST"
  done
}

# release packages on GitHub; the one for this system
REPO="pjlabsdev/hla-wgs"
asset_name() {
  case "$(uname -s)" in
    Darwin) echo "hla-wgs-macos.zip" ;;
    Linux) case "$(uname -m)" in x86_64|amd64) echo "hla-wgs-linux-x86_64.zip" ;; *) echo "" ;; esac ;;
    *) echo "" ;;
  esac
}

# hla-wgs program: next to this file, in the repository build, or in PATH
BIN=""
for c in "$HERE/hla-wgs" "$HERE/bin/hla-wgs" "$HERE/../target/release/hla-wgs" "$(command -v hla-wgs 2>/dev/null)"; do
  if [ -n "$c" ] && [ -x "$c" ]; then BIN="$c"; break; fi
done
WORKLOG="$(mktemp -t hla-wgs-start.XXXXXX)"
# a ZIP unpacked after a browser download marks the program as quarantined, and macOS then stops it
# at once; this file was started on purpose, so the mark is removed
# (the whole folder, so that this file also opens later without the warning)
command -v xattr >/dev/null 2>&1 && xattr -dr com.apple.quarantine "$HERE" 2>/dev/null
[ -n "$BIN" ] && command -v xattr >/dev/null 2>&1 && xattr -d com.apple.quarantine "$BIN" 2>/dev/null

# ── header ───────────────────────────────────────────────────────────────────
clear 2>/dev/null
title "hla-wgs"
printf '\n'
row 2 "hla-wgs" "$(date '+%d.%m.%Y  %H:%M')" "$ACC" "$MUT"
printf '  %s%s%s\n' "$MUT" "$(tr_ "HLA-Typisierung aus dem Genom · nur für Forschung (RUO)" "HLA typing from the genome · research use only (RUO)")" "$RST"
divider
# no program (for example the "Source code" ZIP of a release): offer the ready package of this system
fetch_program() {
  local asset tmp f
  asset="$(asset_name)"
  [ -n "$asset" ] && have_http || return 1
  # without unzip the same package as .tar.gz (tar is always there)
  command -v unzip >/dev/null 2>&1 || asset="${asset%.zip}.tar.gz"
  printf '  %s%s%s\n' "$MUT" "$(tr_ "Das fertige Programm für dieses System kann von GitHub geladen werden ($asset, etwa 3 MB)." "The ready program for this system can be downloaded from GitHub ($asset, about 3 MB).")" "$RST"
  ask "Jetzt herunterladen? [J/n]" "Download it now? [Y/n]"
  local yn; IFS= read -r yn || return 1
  case "$yn" in [nN]*) return 1 ;; esac
  tmp="$(mktemp -d -t hla-wgs-fetch.XXXXXX)"
  printf '\n'
  download "https://github.com/$REPO/releases/latest/download/$asset" "$tmp/$asset" || { result fail "Download" "$asset" "$(secs "$T0")"; rm -rf "$tmp"; return 1; }
  result ok "Download" "$asset" "$(secs "$T0")"
  mkdir -p "$tmp/x"
  case "$asset" in *.tar.gz) tar xzf "$tmp/$asset" -C "$tmp/x" 2>/dev/null ;; *) unzip -o -q "$tmp/$asset" -d "$tmp/x" 2>/dev/null ;; esac
  f="$(find "$tmp/x" -maxdepth 2 -type f -name hla-wgs | head -1)"
  if [ -z "$f" ] || ! cp "$f" "$HERE/hla-wgs"; then result fail "$(tr_ "Entpacken" "Unpacking")" "" ""; rm -rf "$tmp"; return 1; fi
  rm -rf "$tmp"
  chmod +x "$HERE/hla-wgs"
  command -v xattr >/dev/null 2>&1 && xattr -d com.apple.quarantine "$HERE/hla-wgs" 2>/dev/null
  BIN="$HERE/hla-wgs"
  result ok "$(tr_ "Programm" "Program")" "$("$BIN" --version 2>/dev/null)" ""
}
if [ -z "$BIN" ]; then
  printf '\n  %s%s%s\n' "$ERR" "$(tr_ "Das Programm hla-wgs wurde nicht gefunden (neben dieser Datei, in ../target/release oder im PATH)." "The hla-wgs program was not found (next to this file, in ../target/release or in PATH).")" "$RST"
  if ! fetch_program; then
    printf '  %s%s%s\n' "$MUT" "$(tr_ "Das fertige Paket für macOS, Windows und Linux: https://github.com/$REPO/releases/latest (nicht das Quelltext-ZIP). Aus dem Quelltext: cargo build --release" "Ready packages for macOS, Windows and Linux: https://github.com/$REPO/releases/latest (not the source code ZIP). From source: cargo build --release")" "$RST"
    finish 1
  fi
fi

# ── update: on every start ask GitHub for the latest release (5 s at most) and offer it ──
# HLA_WGS_NO_UPDATE=1 skips the check. The reference in ref/ and the results stay untouched.
vernum() { printf '%s' "$1" | sed -E 's/^v//; s/[-+].*//' | awk -F. '{ printf "%d%04d%04d", $1, $2, $3 }'; }
# newer LATEST CURRENT: a release is newer than a development build of the same number (1.1.0-dev)
newer() {
  local a b; a="$(vernum "$1")"; b="$(vernum "$2")"
  [ "$a" -gt "$b" ] && return 0
  [ "$a" = "$b" ] && [ "$2" != "${2%%-*}" ] && [ "$1" = "${1%%-*}" ] && return 0
  return 1
}
check_update() {
  [ "${HLA_WGS_NO_UPDATE:-0}" = 1 ] && return 0
  have_http || return 0
  local cur latest asset tmp dir
  cur="$("$BIN" --version 2>/dev/null | awk '{ print $2 }')"
  latest="$(http "https://api.github.com/repos/$REPO/releases/latest" - 5 'Accept: application/vnd.github+json' 2>/dev/null | sed -n 's/.*"tag_name": *"\([^"]*\)".*/\1/p' | head -1)"
  latest="${latest#v}"
  if [ -z "$latest" ] || [ -z "$cur" ] || ! newer "$latest" "$cur"; then return 0; fi
  asset="$(asset_name)"
  printf '\n'
  row 2 "$(tr_ "Neue Version verfügbar" "New version available")" "$cur → $latest" "$ACC"
  if [ -z "$asset" ]; then
    printf '  %s%s%s\n' "$MUT" "https://github.com/$REPO/releases/latest" "$RST"
    return 0
  fi
  ask "Jetzt aktualisieren? [j/N]" "Update now? [y/N]"
  local yn; IFS= read -r yn || return 0
  case "$yn" in [jJyY]*) ;; *) return 0 ;; esac
  tmp="$(mktemp -d -t hla-wgs-update.XXXXXX)"
  printf '\n'
  download "https://github.com/$REPO/releases/download/v$latest/$asset" "$tmp/$asset" || { result fail "Download" "$asset" "$(secs "$T0")"; rm -rf "$tmp"; return 0; }
  result ok "Download" "$asset" "$(secs "$T0")"
  T0=$(now)
  if ! unzip_to "$tmp/$asset" "$tmp/x"; then result fail "$(tr_ "Entpacken" "Unpacking")" "" "$(secs "$T0")"; rm -rf "$tmp"; return 0; fi
  dir="$(find "$tmp/x" -maxdepth 2 -type f \( -name hla-wgs -o -name hla-wgs.exe \) | head -1)"
  [ -n "$dir" ] || { result fail "$(tr_ "Entpacken" "Unpacking")" "$(tr_ "Programm fehlt im Paket" "program missing in the package")" ""; rm -rf "$tmp"; return 0; }
  dir="$(dirname "$dir")"
  # everything of the package replaces its copy here; ref/ and other files stay. bash reads this
  # running file piece by piece, so it is moved aside first and the new copy gets a fresh file
  mv -f "$HERE/$(basename "$0")" "$tmp/running.command" 2>/dev/null
  (cd "$dir" && tar cf - .) | (cd "$HERE" && tar xf -) || { result fail "Update" "$(tr_ "Dateien nicht ersetzbar" "files could not be replaced")" ""; rm -rf "$tmp"; return 0; }
  chmod +x "$HERE/hla-wgs" "$HERE"/*.command "$HERE"/*.sh 2>/dev/null
  command -v xattr >/dev/null 2>&1 && xattr -dr com.apple.quarantine "$HERE" 2>/dev/null
  rm -rf "$tmp"
  result ok "Update" "$latest" "$(secs "$T0")"
  printf '  %s%s%s\n' "$MUT" "$(tr_ "Startet neu …" "Restarting …")" "$RST"
  sleep 1
  HLA_WGS_NO_UPDATE=1 exec bash "$0" "$@"
}
check_update "$@"

# ── reference: HLA_WGS_DB, else ref/hladb in the folder of this file (built there on the first start) ──
# Another IPD-IMGT/HLA release in one step: HLA_WGS_RELEASE=3.67 builds ref/hladb_3.67 beside the
# 3.66 reference and carries the repeat mask over from it (no genome needed).
REL="${HLA_WGS_RELEASE:-$BASE_REL}"
case "$REL" in
  [0-9].[0-9][0-9]|[0-9].[0-9][0-9].[0-9]) REL="$(printf '%s' "$REL" | cut -d. -f1,2)" ;;
  *) printf '\n  %s%s %s%s\n' "$ERR" "$(tr_ "HLA_WGS_RELEASE muss wie 3.67 aussehen:" "HLA_WGS_RELEASE must look like 3.67:")" "$REL" "$RST"; finish 1 ;;
esac
BASE_DB="$HERE/ref/hladb"
if [ "$REL" = "$BASE_REL" ]; then DB="${HLA_WGS_DB:-$BASE_DB}"; else DB="${HLA_WGS_DB:-$HERE/ref/hladb_$REL}"; fi
relbranch() { printf '%s' "$1" | awk -F. '{ printf "%d%02d0", $1, $2 }'; }  # 3.66 -> 3660

DBFMT_NEED="$("$BIN" --db-format 2>/dev/null || echo 1)"
case "$DBFMT_NEED" in *[!0-9]*|"") DBFMT_NEED=1 ;; esac
dbformat() { local f; f="$(cat "$1/format" 2>/dev/null || echo 1)"; case "$f" in *[!0-9]*|"") f=1 ;; esac; printf '%s' "$f"; }

build_ref() {  # build_ref DIR RELEASE ASK: download hla.dat of the release (ASK=1: or take a dropped one) and build the database
  local db="$1" rel="$2" work dat freq
  work="$(dirname "$db")"; mkdir -p "$db"
  printf '  %s%s%s\n' "$MUT" "$db" "$RST"
  dat=""
  if [ "$3" = 1 ]; then
    askpath "hla.dat hineinziehen oder Pfad eingeben, oder nur Enter zum Herunterladen (etwa 45 MB):" "Drop hla.dat or enter its path, or just press Enter to download it (about 45 MB):" empty
    dat="$REPLY_PATH"
  fi
  printf '\n'
  T0=$(now)
  if [ -z "$dat" ]; then
    download "https://github.com/ANHIG/IMGTHLA/raw/$(relbranch "$rel")/hla.dat.zip" "$work/hla.dat.zip" || { result fail "Download" "IPD-IMGT/HLA $rel" "$(secs "$T0")"; finish 1; }
    result ok "Download" "$(awk -v s="$(stat -f %z "$work/hla.dat.zip" 2>/dev/null || stat -c %s "$work/hla.dat.zip" 2>/dev/null || echo 0)" 'BEGIN{printf "%.1f MB", s/1048576}')" "$(secs "$T0")"
    step "$(tr_ "Entpacken" "Unpacking")" unzip_to "$work/hla.dat.zip" "$work" || { result fail "$(tr_ "Entpacken" "Unpacking")" "" "$(secs "$T0")"; finish 1; }
    result ok "$(tr_ "Entpacken" "Unpacking")" "hla.dat" "$(secs "$T0")"
    dat="$work/hla.dat"
  fi
  freq="$HERE/freq_1000g_2field.json"
  [ -f "$freq" ] || freq="$HERE/../data/freq_1000g_2field.json"
  if [ ! -f "$freq" ]; then
    freq="$work/freq_1000g_2field.json"
    [ -f "$freq" ] || http "$FREQ_URL" "$freq" || { result fail "$(tr_ "Häufigkeitstabelle" "Frequency table")" "" ""; finish 1; }
  fi
  step "$(tr_ "Datenbank bauen" "Building the database")" "$BIN" build-db "$dat" "$freq" "$db" || { result fail "$(tr_ "Datenbank" "Database")" "" "$(secs "$T0")"; cat "$WORKLOG"; finish 1; }
  result ok "$(tr_ "Datenbank" "Database")" "build-db" "$(secs "$T0")"
  # the downloaded hla.dat is only needed for the build (about 390 MB); a dropped one is left alone
  if [ "$dat" = "$work/hla.dat" ]; then rm -f "$work/hla.dat" "$work/hla.dat.zip"; fi
}
shipped_mask() {  # repeat mask of the 3.66 panel (allele names and intervals only): next to this file, in the repository, or downloaded
  local c
  for c in "$HERE/panel_mask_3.66_v3.bed" "$HERE/../data/panel_mask_3.66_v3.bed"; do
    if [ -s "$c" ]; then cp "$c" "$1/panel.fa.mask.bed"; break; fi
  done
  [ -s "$1/panel.fa.mask.bed" ] || http "$MASK_URL" "$1/panel.fa.mask.bed" || rm -f "$1/panel.fa.mask.bed"
  [ -s "$1/panel.fa.mask.bed" ]
}

# a database built by an older program version is rebuilt (format number in $DB/format)
DBOLD=0
if [ -f "$DB/hladb.json.gz" ] && [ "$(dbformat "$DB")" -lt "$DBFMT_NEED" ]; then DBOLD=1; fi
if [ ! -f "$DB/hladb.json.gz" ] || [ ! -f "$DB/panel.fa" ] || [ "$DBOLD" = 1 ]; then
  printf '\n'
  if [ "$DBOLD" = 1 ]; then
    row 2 "$(tr_ "Referenz wird erneuert" "Reference is renewed")" "IPD-IMGT/HLA $REL" "$ACC"
    printf '  %s%s%s\n' "$MUT" "$(tr_ "Diese Programmversion baut die Referenz genauer (Introns aller Allelgruppen, vor allem DRB1, DRB3, DRB4)." "This program version builds a more accurate reference (introns of all allele groups, above all DRB1, DRB3, DRB4).")" "$RST"
  else
    row 2 "$(tr_ "Einmalige Einrichtung" "One-time setup")" "IPD-IMGT/HLA $REL" "$ACC"
  fi
  # a rebuilt panel needs its own mask (build-db writes the one of 3.66, the others follow below)
  rm -f "$DB/panel.fa.mask.bed"
  if [ "$REL" = "$BASE_REL" ]; then build_ref "$DB" "$REL" 1; else build_ref "$DB" "$REL" 0; fi
fi
# G and P groups (WMDA files of the same release); without them the groups stay empty
if [ ! -f "$DB/hla_nom_g.txt" ] || [ ! -f "$DB/hla_nom_p.txt" ]; then
  T0=$(now)
  WMDA_URL="https://github.com/ANHIG/IMGTHLA/raw/$(relbranch "$REL")/wmda"
  if http "$WMDA_URL/hla_nom_g.txt" "$DB/hla_nom_g.txt" && http "$WMDA_URL/hla_nom_p.txt" "$DB/hla_nom_p.txt"; then
    result ok "$(tr_ "G- und P-Gruppen" "G and P groups")" "hla_nom_g/p" "$(secs "$T0")"
  else
    rm -f "$DB/hla_nom_g.txt" "$DB/hla_nom_p.txt"
    result fail "$(tr_ "G- und P-Gruppen" "G and P groups")" "$(tr_ "weiter ohne" "continuing without")" "$(secs "$T0")"
  fi
fi
# serological equivalents (WMDA files of the same release): antigens on the result page
if [ ! -f "$DB/rel_dna_ser.txt" ] || [ ! -f "$DB/rel_ser_ser.txt" ]; then
  T0=$(now)
  WMDA_URL="https://github.com/ANHIG/IMGTHLA/raw/$(relbranch "$REL")/wmda"
  if http "$WMDA_URL/rel_dna_ser.txt" "$DB/rel_dna_ser.txt" && http "$WMDA_URL/rel_ser_ser.txt" "$DB/rel_ser_ser.txt"; then
    result ok "$(tr_ "Serologische Antigene" "Serological antigens")" "rel_dna_ser" "$(secs "$T0")"
  else
    rm -f "$DB/rel_dna_ser.txt" "$DB/rel_ser_ser.txt"
    result fail "$(tr_ "Serologische Antigene" "Serological antigens")" "$(tr_ "weiter ohne" "continuing without")" "$(secs "$T0")"
  fi
fi
# repeat mask: shipped for the 3.66 panel; for another release it is carried over from the 3.66
# reference (set up first if it is missing); building it from a GRCh38 FASTA remains possible
if [ ! -f "$DB/panel.fa.mask.bed" ]; then
  T0=$(now)
  if [ "$REL" = "$BASE_REL" ]; then
    shipped_mask "$DB" && result ok "$(tr_ "Wiederholungsmaske" "Repeat mask")" "IMGT $BASE_REL" "$(secs "$T0")"
  else
    if [ ! -f "$BASE_DB/panel.fa" ] || [ "$(dbformat "$BASE_DB")" -lt "$DBFMT_NEED" ]; then
      row 2 "$(tr_ "Vorlage für die Wiederholungsmaske" "Template for the repeat mask")" "IPD-IMGT/HLA $BASE_REL" "$ACC"
      build_ref "$BASE_DB" "$BASE_REL" 0
    fi
    [ -s "$BASE_DB/panel.fa.mask.bed" ] || shipped_mask "$BASE_DB"
    T0=$(now)
    if [ -s "$BASE_DB/panel.fa.mask.bed" ] && step "$(tr_ "Wiederholungsmaske übertragen" "Carrying the repeat mask over")" "$BIN" build-mask "$DB" --from "$BASE_DB" && [ -s "$DB/panel.fa.mask.bed" ]; then
      result ok "$(tr_ "Wiederholungsmaske" "Repeat mask")" "$(tr_ "übertragen von" "carried over from") $BASE_REL" "$(secs "$T0")"
    else
      rm -f "$DB/panel.fa.mask.bed"
    fi
  fi
fi
if [ ! -f "$DB/panel.fa.mask.bed" ]; then
  printf '  %s%s%s\n' "$ERR" "$(tr_ "Ohne Wiederholungsmaske ist das Ergebnis weniger zuverlässig." "Without the repeat mask the result is less reliable.")" "$RST"
  askpath "Wiederholungsmaske (einmalig): Genom GRCh38 als FASTA hineinziehen, oder Enter zum Überspringen:" "Repeat mask (once): drop the GRCh38 genome FASTA, or press Enter to skip:" empty
  if [ -n "$REPLY_PATH" ]; then
    printf '\n'
    if step "$(tr_ "Wiederholungsmaske bauen" "Building the repeat mask")" "$BIN" build-mask "$DB" "$REPLY_PATH"; then
      result ok "$(tr_ "Wiederholungsmaske" "Repeat mask")" "build-mask" "$(secs "$T0")"
    else
      result fail "$(tr_ "Wiederholungsmaske" "Repeat mask")" "$(tr_ "weiter ohne Maske" "continuing without")" "$(secs "$T0")"
    fi
  fi
fi

# ── input ────────────────────────────────────────────────────────────────────
askpath "BAM, CRAM oder FASTQ (R1) hier hineinziehen oder Pfad eingeben, dann Enter:" "Drop a BAM, CRAM or FASTQ (R1) here or enter its path, then press Enter:"
IN="$REPLY_PATH"
lower="$(printf '%s' "$IN" | tr '[:upper:]' '[:lower:]')"
EXTRA=(); LONG=0; IN2=""
stop() { printf '  %s%s%s\n' "$ERR" "$1" "$RST"; finish 1; }
case "$lower" in
  *.bam)
    if [ ! -f "$IN.bai" ] && [ ! -f "${IN%.*}.bai" ] && [ ! -f "$IN.csi" ]; then stop "$(tr_ "Zur BAM fehlt der Index (.bai daneben)." "The BAM index (.bai) is missing.")"; fi ;;
  *.cram)
    [ -f "$IN.crai" ] || stop "$(tr_ "Zur CRAM fehlt der Index (.crai daneben)." "The CRAM index (.crai) is missing.")" ;;
  *.fq|*.fastq|*.fq.gz|*.fastq.gz) ;;
  *) stop "$(tr_ "Unbekanntes Format. Erlaubt sind BAM, CRAM oder FASTQ." "Unknown format. Allowed are BAM, CRAM or FASTQ.")" ;;
esac
# long reads (PacBio HiFi) only on request: HLA_WGS_LONG=1 or the argument --long
if [ "${HLA_WGS_LONG:-0}" = 1 ] || [ "${1:-}" = "--long" ]; then LONG=1; fi
if [ "$LONG" = 0 ]; then
  case "$lower" in
    # CRAM: the GRCh38/GRCh37 reference windows hla-wgs reads are built into the program
    *.fq|*.fastq|*.fq.gz|*.fastq.gz) askpath "Zweite FASTQ-Datei (R2) hineinziehen:" "Drop the second FASTQ file (R2):"; IN2="$REPLY_PATH"
      printf '  %s%s%s\n' "$MUT" "$(tr_ "FASTQ: Das Programm liest alle Reads des Genoms, nicht nur die HLA-Region wie bei einer BAM. Das dauert deutlich länger. Weitere Programme braucht es nicht." "FASTQ: the program reads every read of the genome, not only the HLA region as with a BAM. This takes much longer. No other programs are needed.")" "$RST" ;;
  esac
fi

# sample name and an output folder that holds no earlier result
S="$(basename "$IN")"
for x in .fastq.gz .fq.gz .fastq .fq .bam .cram .BAM .CRAM; do S="${S%"$x"}"; done
# FASTQ: drop the read-1 part of the name (PJ_R1, PJ_1, Illumina S1_L001_R1_001)
case "$lower" in *.fq|*.fastq|*.fq.gz|*.fastq.gz) S="$(printf '%s' "$S" | sed -E 's/_S[0-9]+_L[0-9]{3}_R1_001$//; s/_L[0-9]{3}_R1_001$//; s/_R1_001$//; s/([._])[Rr]?1$//')" ;; esac
# only letters, digits, dot, underscore and hyphen, so spaces or quotes in a file name break nothing
S="$(printf '%s' "$S" | tr -c 'A-Za-z0-9._-' '_')"
[ -z "$S" ] && S=sample
OUT="$HOME/Downloads/hla-wgs-$S"; n=2
while [ -e "$OUT/$S.tsv" ] || [ -e "$OUT/$S.long.tsv" ]; do OUT="$HOME/Downloads/hla-wgs-$S-$n"; n=$((n + 1)); done
T="$( (sysctl -n hw.ncpu 2>/dev/null || nproc 2>/dev/null || echo 4) | head -1)"
SHOWOUT="$OUT"; case "$OUT" in "$HOME"/*) SHOWOUT="~/${OUT#"$HOME"/}" ;; esac

printf '\n'
divider
row 2 "$(tr_ "Probe" "Sample")" "$S" "$MUT" ""
row 2 "$(tr_ "Eingabe" "Input")" "$(basename "$IN")" "$MUT" ""
row 2 "$(tr_ "Ausgabe" "Output")" "$SHOWOUT" "$MUT" ""
row 2 "Threads" "$T$( [ "$LONG" = 1 ] && printf '  ·  HiFi')" "$MUT" ""
divider
ask "Start mit Enter (oder Strg-C zum Abbrechen)" "Press Enter to start (or Ctrl-C to cancel)"; read -r _ || exit 1
mkdir -p "$OUT" || finish 1
LOG="$OUT/$S.log"

# ── run with progress ────────────────────────────────────────────────────────
printf '\n'
title "hla-wgs · $S"
if [ "$DE" = 1 ]; then export HLA_WGS_LANG=de; else export HLA_WGS_LANG=en; fi   # language of the result page PREFIX.html
START=$(now)
if [ "$LONG" = 1 ]; then
  "$BIN" long "$DB" "$IN" "$OUT/$S" "$T" >"$LOG" 2>&1 & PID=$!; TAB="$OUT/$S.long.tsv"
elif [ -n "$IN2" ]; then
  "$BIN" "$DB" "$IN" "$IN2" "$OUT/$S" "$T" >"$LOG" 2>&1 & PID=$!; TAB="$OUT/$S.conf.tsv"
else
  "$BIN" "$DB" "$IN" "$OUT/$S" "$T" ${EXTRA[@]+"${EXTRA[@]}"} >"$LOG" 2>&1 & PID=$!; TAB="$OUT/$S.conf.tsv"
fi

# phases from the log: reading ([input] or "panel mapped reads"), typing (one "groups" and one
# "done" line per gene), writing (after "total")
L_READ="$(tr_ "Reads lesen" "Reading reads")"; L_READ_OK="$(tr_ "Reads gelesen" "Reads read")"
L_TYPE="$(tr_ "Typisierung" "Typing")"; L_WRITE="$(tr_ "Ergebnis schreiben" "Writing results")"
phase=1; i=0; T0=$START; cursor l
while kill -0 "$PID" 2>/dev/null; do
  if [ "$phase" = 1 ] && grep -q -e '^\[input\]' -e 'panel mapped reads' "$LOG" 2>/dev/null; then
    clearline
    pairs="$(sed -n 's/.* \([0-9][0-9]*\) pairs.*/\1/p' "$LOG" | head -1)"
    if [ -n "$pairs" ]; then result ok "$L_READ_OK" "$(group "$pairs") $(tr_ "Paare" "pairs")" "$(secs "$T0")"
    else result ok "$L_READ_OK" "" "$(secs "$T0")"; fi
    phase=2; T0=$(now)
  fi
  if [ "$phase" = 2 ]; then
    genes=$(grep -c ' groups \[' "$LOG" 2>/dev/null); done_=$(grep -c ' done$' "$LOG" 2>/dev/null)
    last="$(grep ' done$' "$LOG" 2>/dev/null | tail -1 | awk '{print $(NF-1)}')"
    if grep -q '\] total$' "$LOG" 2>/dev/null; then
      clearline; result ok "$L_TYPE" "$done_ $(tr_ "Gene" "genes")" "$(secs "$T0")"; phase=3; T0=$(now)
    else
      spin "$i" "$L_TYPE  $(bar "$done_" "${genes:-0}" 24)  $MUT$done_ / ${genes:-0}  $last$RST"
    fi
  elif [ "$phase" = 1 ]; then
    spin "$i" "$L_READ  $MUT$(secs "$T0")$RST"
  else
    spin "$i" "$L_WRITE"
  fi
  i=$((i + 1)); sleep 0.1
done
wait "$PID"; rc=$?; PID=""; clearline; cursor h
if [ "$rc" = 0 ]; then
  [ "$phase" = 1 ] && result ok "$L_READ_OK" "" "$(secs "$T0")"
  [ "$phase" -le 2 ] && result ok "$L_TYPE" "" "$(secs "$T0")"
  result ok "$(tr_ "Ergebnis geschrieben" "Results written")" "$(basename "$TAB")" "$(secs "$T0")"
  # a kir-wgs result of the same sample (HLA_WGS_KIR=KIR.json, else the newest
  # ~/Downloads/kir-wgs-SAMPLE*/SAMPLE.json, where the kir-wgs start file writes): the
  # receptor-ligand pairs go next to the result and into the result page
  KIRJ=""; KIRPAIRS=0
  if [ "$LONG" = 0 ] && [ -f "$OUT/$S.json" ]; then
    if [ -n "${HLA_WGS_KIR:-}" ]; then KIRJ="$HLA_WGS_KIR"
    else
      for f in "$HOME/Downloads/kir-wgs-$S/$S.json" "$HOME/Downloads/kir-wgs-$S"-[0-9]*/"$S.json"; do
        [ -f "$f" ] && grep -q '"genome.kir.v1"' "$f" 2>/dev/null || continue
        if [ -z "$KIRJ" ] || [ "$f" -nt "$KIRJ" ]; then KIRJ="$f"; fi
      done
    fi
    if [ -n "$KIRJ" ]; then
      if "$BIN" kir-ligands "$OUT/$S.json" "$KIRJ" "$OUT/$S" >"$OUT/$S.kir-ligands.log" 2>&1; then
        KIRPAIRS=1; result ok "$(tr_ "KIR-Liganden" "KIR ligands")" "$S.kir-ligands.tsv" ""
      else
        result fail "$(tr_ "KIR-Liganden" "KIR ligands")" "$S.kir-ligands.log" ""
      fi
    fi
  fi
  [ -f "$OUT/$S.html" ] && result ok "$(tr_ "Ergebnisseite" "Result page")" "$S.html" ""
fi

printf '\n'
divider
if [ "$rc" != 0 ]; then
  row 2 "$(tr_ "Fehler $rc" "Error $rc")" "$(secs "$START")" "$ERR"
  tail -3 "$LOG" | sed "s/^/    $MUT/; s/\$/$RST/"
  printf '    %s%s %s%s\n' "$MUT" "$(tr_ "Protokoll:" "Log:")" "$LOG" "$RST"
  finish "$rc"
fi
row 2 "$(tr_ "Fertig" "Done")" "$(secs "$START")" "$OK"
printf '\n'
cols() { if command -v column >/dev/null 2>&1; then column -t -s "$(printf '\t')"; else cat; fi; }
# genes estimated at 0 copies (PREFIX.tsv, column copies) are absent: the table lists them as such
# instead of the nearest database allele that PREFIX.conf.tsv still carries for them
if [ -f "$OUT/$S.tsv" ] && [ "$LONG" = 0 ]; then
  # in the gene order of PREFIX.tsv; an absent gene or one without a result keeps its place
  awk -F'\t' -v no="$(tr_ "nicht vorhanden" "absent")" -v nr="$(tr_ "kein Ergebnis" "no result")" '
    FNR == NR { if (FNR > 1) { ord[++n] = $1; cp[$1] = $8 } next }
    FNR == 1 { print; next } { row[$1] = row[$1] $0 "\n" }
    END { for (i = 1; i <= n; i++) { g = ord[i]
      if (cp[g] == "0") print g "\t-\t" no "\t-\t0"
      else if (g in row) printf "%s", row[g]
      else print g "\t-\t" nr "\t-\t-" } }' "$OUT/$S.tsv" <(cut -f1-5 "$TAB")
else
  cut -f1-5 "$TAB"
fi |
  cols | awk -v m="$MUT" -v r="$RST" -v g="$OK" 'NR==1 { print "  " m $0 r; next } { line = "  " $0; if ($NF == "4") sub(/4$/, g "4" r, line); print line }'
printf '\n  %s%s%s\n' "$MUT" "$(tr_ "safe_call und resolution: so viele Felder, wie die Reads tragen. Maßgeblich ist der sichere Ruf." "safe_call and resolution: as many fields as the reads support. Use the safe call.")" "$RST"
if [ "$LONG" = 0 ] && [ -f "$OUT/$S.json" ]; then
  if [ "${KIRPAIRS:-0}" = 1 ]; then
    printf '  %s%s%s\n' "$MUT" "$(tr_ "KIR-Rezeptoren und ihre HLA-Liganden stehen in der Ergebnisseite (zusammengeführt mit dem kir-wgs-Ergebnis dieser Probe)." "KIR receptors and their HLA ligands are on the result page (joined with the kir-wgs result of this sample).")" "$RST"
  elif [ -z "${KIRJ:-}" ]; then
    printf '  %s%s%s\n' "$MUT" "$(tr_ "KIR-Rezeptoren und ihre HLA-Liganden: kein kir-wgs-Ergebnis für $S gefunden. Nach einem kir-wgs-Lauf derselben Datei:" "KIR receptors and their HLA ligands: no kir-wgs result for $S found. After a kir-wgs run of the same file:")" "$RST"
    printf '    %s"%s" kir-ligands "%s" KIR.json "%s"%s\n' "$MUT" "$BIN" "$OUT/$S.json" "$OUT/$S" "$RST"
  fi
fi
printf '  %s%s%s\n' "$MUT" "$SHOWOUT" "$RST"
title "hla-wgs · $S · $(tr_ "fertig" "done")"
if [ "$(uname -s)" = Darwin ] && command -v open >/dev/null 2>&1; then open "$OUT"; [ -f "$OUT/$S.html" ] && open "$OUT/$S.html"
elif command -v xdg-open >/dev/null 2>&1; then [ -f "$OUT/$S.html" ] && xdg-open "$OUT/$S.html" >/dev/null 2>&1 &
fi
finish 0
