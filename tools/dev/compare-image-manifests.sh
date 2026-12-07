#!/usr/bin/env bash
# Compares two images' dependency manifests (/opt/dndsr-image-manifest/, unpacked to folders).
#   tools/dev/compare-image-manifests.sh OLD_DIR NEW_DIR
# Prints, for each file, "same" or the changed lines. Expected between two builds of the same
# lock: dndsR's own version in dndsr-package-versions.tsv, and possibly Ubuntu packages in
# dpkg.tsv, which the Dockerfile records but does not pin (docs/dev/RELEASE.md). Anything else
# (R or conda packages, binaries, build arguments) is a dependency change to investigate.
# Exits 0 when only expected files differ, 1 otherwise.
set -u
[ $# -eq 2 ] && [ -d "$1" ] && [ -d "$2" ] || { echo "usage: $0 OLD_DIR NEW_DIR" >&2; exit 2; }
old=$1 new=$2
unexpected=0
for f in $( (ls "$old"; ls "$new") | sort -u); do
  if [ ! -f "$old/$f" ] || [ ! -f "$new/$f" ]; then
    echo "$f: only in $([ -f "$old/$f" ] && echo old || echo new)"
    unexpected=1
    continue
  fi
  if cmp -s "$old/$f" "$new/$f"; then echo "$f: same"; continue; fi
  changes=$(diff "$old/$f" "$new/$f" | grep -E '^[<>]')
  case $f in
    dndsr-package-versions.tsv)
      other=$(printf '%s\n' "$changes" | grep -vE '^[<>] dndsR	')
      [ -z "$other" ] && { echo "$f: only dndsR's own version: $(printf '%s' "$changes" | tr '\t\n' '  ')"; continue; }
      unexpected=1 ;;
    dpkg.tsv) ;;
    *) unexpected=1 ;;
  esac
  echo "$f: $(printf '%s\n' "$changes" | grep -c '^<') removed or old, $(printf '%s\n' "$changes" | grep -c '^>') added or new"
  printf '%s\n' "$changes" | head -40 | sed 's/^/    /'
done
if [ "$unexpected" = 1 ]; then
  echo "compare-image-manifests: dependencies differ beyond dndsR's version and Ubuntu packages"
  exit 1
fi
echo "compare-image-manifests: no dependency difference beyond dndsR's version and Ubuntu packages"
