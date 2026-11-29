#!/usr/bin/env bash
# Runs a command with the external engines (DIAMOND, BLAST, MAFFT, HyPhy, PAML, KaKs_Calculator)
# removed from PATH, as on the GitHub runners that run R CMD check. A test that needs one of them
# must skip, or pass aligner = "blast" when it stops before any alignment; a test that calls one
# by default fails here as it would in CI. Used by tools/dev/rcmd-check.sh inside the image.
#   tools/dev/without-engines.sh <command> [args...]
set -eu
hide="diamond blastp blastn makeblastdb mafft hyphy HYPHYMP codeml KaKs_Calculator"
farm=$(mktemp -d)
new=
IFS=: read -r -a dirs <<<"$PATH"
for d in "${dirs[@]}"; do
  [ -d "$d" ] || continue
  case ":$new:" in *":$d:"*) continue ;; esac            # PATH may list a directory twice
  link="$farm/$(printf '%s' "$d" | tr / _)"
  [ -d "$link" ] && continue
  found=
  for b in $hide; do [ -e "$d/$b" ] && found=1; done
  if [ -z "$found" ]; then new="$new${new:+:}$d"; continue; fi
  # A copy of the directory without the engines, as symbolic links.
  mkdir -p "$link"
  for f in "$d"/*; do
    n=$(basename "$f")
    case " $hide " in *" $n "*) ;; *) ln -s "$f" "$link/$n" ;; esac
  done
  new="$new${new:+:}$link"
done
export PATH="$new"
for b in $hide; do
  if command -v "$b" >/dev/null 2>&1; then echo "without-engines: $b still on PATH" >&2; exit 1; fi
done
exec "$@"
