#!/usr/bin/env bash
# Lists the container image's build inputs at a commit (default HEAD) of the repository in the
# current directory, read from that commit's .dockerignore, which must be an allow-list: "*",
# then "!path" lines.
#   tools/dev/image-inputs.sh [--files] [commit]
# Default: git pathspecs of everything that determines the image: the build context, plus
#   tools/Dockerfile, .dockerignore itself, and .github/workflows/publish.yaml (the build command).
#   `git diff --quiet A B -- $(tools/dev/image-inputs.sh A)` is then true only if an image built
#   from A has the same inputs as one built from B.
# --files: the tracked files of the build context only, which the Dockerfile copies to /opt/dndsR.
# Exits 2 if the commit has no allow-list .dockerignore (images built before 0.5.1 used the whole
# repository as their context).
set -eu
files=0
if [ "${1:-}" = --files ]; then files=1; shift; fi
commit=${1:-HEAD}
root=$(git rev-parse --show-toplevel)
cd "$root"
spec=$(git show "$commit:.dockerignore" 2>/dev/null) || { echo "image-inputs: $commit has no .dockerignore" >&2; exit 2; }
paths=()
first=1
while IFS= read -r line; do
  line=${line%%#*}
  line=$(printf '%s' "$line" | tr -d '[:space:]')
  [ -n "$line" ] || continue
  if [ "$first" = 1 ]; then
    [ "$line" = '*' ] || { echo "image-inputs: $commit's .dockerignore is not an allow-list (first rule '$line', not '*')" >&2; exit 2; }
    first=0
    continue
  fi
  case $line in
    '!'*) p=${line#!} ;;
    *) echo "image-inputs: unsupported .dockerignore rule '$line' at $commit (only '*' and '!path')" >&2; exit 2 ;;
  esac
  printf '%s' "$p" | grep -Eq '^[A-Za-z0-9._-]+(/[A-Za-z0-9._-]+)*$' || {
    echo "image-inputs: unsupported path '$p' at $commit (no globs, no trailing or leading slash)" >&2; exit 2; }
  paths+=("$p")
done <<<"$spec"
[ "${#paths[@]}" -gt 0 ] || { echo "image-inputs: $commit's .dockerignore lists no inputs" >&2; exit 2; }
if [ "$files" = 1 ]; then
  git ls-tree -r --name-only "$commit" -- "${paths[@]}"
else
  printf '%s\n' "${paths[@]}" tools/Dockerfile .dockerignore .github/workflows/publish.yaml
fi
