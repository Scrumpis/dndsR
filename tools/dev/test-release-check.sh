#!/usr/bin/env bash
# Tests tools/dev/image-inputs.sh and tools/dev/release-check.sh offline, in a disposable
# synthetic repository (no network, no Docker; the image digest and source commit are given).
#   tools/dev/test-release-check.sh
set -u
here=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
pass=0 failed=0
ok() { pass=$((pass + 1)); printf 'ok    %s\n' "$1"; }
bad() { failed=$((failed + 1)); printf 'FAIL  %s\n' "$1"; }
expect() { # expect <exit code> <description> <command...>
  want=$1 what=$2; shift 2
  out=$("$@" 2>&1); got=$?
  if [ "$got" = "$want" ]; then ok "$what"; else bad "$what (exit $got, wanted $want)"; printf '%s\n' "$out" | sed 's/^/      /' | tail -15; fi
}

old=sha256:$(printf '1%.0s' $(seq 64))
new=sha256:$(printf '2%.0s' $(seq 64))
repo=$work/repo
mkdir -p "$repo/tools/dev" "$repo/R" "$repo/man" "$repo/inst" "$repo/docs/tutorials" "$repo/docs/dev" \
  "$repo/skills/dndsr" "$repo/.github/workflows"
cp "$here/release-check.sh" "$here/image-inputs.sh" "$here/registry-image.py" "$repo/tools/dev/"
cd "$repo"
git init -q && git config user.email t@example.org && git config user.name test
printf 'Package: x\nVersion: 1.2.3\n' > DESCRIPTION
printf '# dndsR 1.2.3\n' > NEWS.md
printf 'version: 1.2.3\n' > CITATION.cff
printf 'f <- function() 1\n' > R/f.R
touch NAMESPACE LICENSE LICENSE.md man/f.Rd inst/x tools/Dockerfile .github/workflows/publish.yaml
printf '*\n!DESCRIPTION\n!NAMESPACE\n!NEWS.md\n!LICENSE\n!LICENSE.md\n!R\n!man\n!inst\n' > .dockerignore
docs() { # the user documents, naming digest $1
  for f in README.md INSTALL.md docs/tutorials/getting-started.md; do
    printf 'git clone --branch v1.2.3 https://example.org/x\nsingularity pull x.sif docker://scrumpis/dndsr@%s\n' "$1" > "$f"
  done
  printf -- '---\nmetadata:\n  software-version: "1.2.3"\n---\ndocker://scrumpis/dndsr@%s\n' "$1" > skills/dndsr/SKILL.md
  printf '# 1.2.3\nImage: scrumpis/dndsr@%s\n' "$1" > docs/dev/release-notes-1.2.3.md
}
docs "$old"
git add -A && git commit -qm image-source && image=$(git rev-parse HEAD)

# image-inputs.sh
expect 0 "image-inputs: an allow-list gives the inputs" tools/dev/image-inputs.sh
[ "$(tools/dev/image-inputs.sh | paste -sd' ')" = "DESCRIPTION NAMESPACE NEWS.md LICENSE LICENSE.md R man inst tools/Dockerfile .dockerignore .github/workflows/publish.yaml" ] \
  && ok "image-inputs: lists the context, Dockerfile, .dockerignore and publish workflow" || bad "image-inputs: wrong list: $(tools/dev/image-inputs.sh | paste -sd' ')"
[ "$(tools/dev/image-inputs.sh --files | grep -c .)" = 8 ] && ok "image-inputs --files: the tracked context files" || bad "image-inputs --files: $(tools/dev/image-inputs.sh --files | paste -sd' ')"

# The digest commit: documents only. Checks pass against the image built before it.
docs "$new"
git commit -qam digest
expect 0 "release-check: documents-only change after the image passes" tools/dev/release-check.sh --digest "$new" --image-commit "$image"
expect 1 "release-check: a digest other than the published one fails" tools/dev/release-check.sh --digest "$old" --image-commit "$image"
expect 1 "release-check: an unknown image commit fails" tools/dev/release-check.sh --digest "$new" --image-commit 0123456789abcdef0123456789abcdef01234567
expect 0 "release-check --warn: reports but does not fail" tools/dev/release-check.sh --warn --digest "$old" --image-commit "$image"

# Interim wording, a stale clone command, a version mismatch, a second digest
for change in \
  "printf 'Until the v1.2.2 image is published, use the old one.\n' >> README.md" \
  "printf 'Status: experimental, development code.\n' >> docs/tutorials/getting-started.md" \
  "sed -i 's/v1.2.3/v1.2.2/' INSTALL.md" \
  "sed -i 's/1.2.3/1.2.4/' CITATION.cff" \
  "printf 'docker://scrumpis/dndsr@%s\n' $old >> docs/tutorials/getting-started.md"; do
  git checkout -q -- .
  eval "$change"
  expect 1 "release-check: fails after: $change" tools/dev/release-check.sh --digest "$new" --image-commit "$image"
  git checkout -q -- .
done

# A change to an image input after the image: R code, the Dockerfile, the allow-list itself
for f in R/f.R tools/Dockerfile .dockerignore man/f.Rd; do
  printf '# changed\n' >> "$f"
  git commit -qam "change $f"
  expect 1 "release-check: fails when $f changed after the image" tools/dev/release-check.sh --digest "$new" --image-commit "$image"
  git revert --no-edit HEAD >/dev/null
done
expect 0 "release-check: passes again once the inputs match" tools/dev/release-check.sh --digest "$new" --image-commit "$image"

# Images built before the allow-list cannot be compared
printf '.git\n*.log\n' > .dockerignore && git commit -qam old-style && oldstyle=$(git rev-parse HEAD)
expect 2 "image-inputs: refuses a .dockerignore that is not an allow-list" tools/dev/image-inputs.sh "$oldstyle"
printf '*\n!R/*.R\n' > .dockerignore && git commit -qam glob
expect 2 "image-inputs: refuses globs" tools/dev/image-inputs.sh
expect 1 "release-check: fails when the image commit has no allow-list" tools/dev/release-check.sh --digest "$new" --image-commit "$oldstyle"

echo "release-check tests: $pass passed, $failed failed"
[ "$failed" = 0 ]
