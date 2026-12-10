#!/usr/bin/env bash
# Checks that the checked-out commit is ready to be a release of its published image.
#   tools/dev/release-check.sh [--warn | --require-image] [--digest sha256:... --image-commit SHA]
#
# Run from the repository to be tagged. The version is DESCRIPTION's. Without --digest, the image
# is looked up on Docker Hub as scrumpis/dndsr:v<version> (tools/dev/registry-image.py); if it
# does not exist yet, this is not a release stage, and the check passes with a note (or fails, with
# --require-image, as the tag workflow uses it). Otherwise:
#   1. DESCRIPTION, the skill, CITATION.cff and NEWS.md give the same version.
#   2. Every image digest in the user documents (README, INSTALL, tutorials, skill) and the
#      release notes is the published one, and every clone command names v<version>.
#   3. The image's build inputs (tools/dev/image-inputs.sh) are identical between the commit the
#      image was built from (its revision label) and this commit.
#   4. No interim release wording is left in the user documents or release notes.
# Exits 1 on any failure. With --warn, it only reports, and exits 0, without GitHub annotations:
# ordinary development (dev, between releases) is not held to release checks. Docs:
# docs/dev/RELEASE.md.
set -u
warn=0 require=0 digest="" image_commit=""
while [ $# -gt 0 ]; do
  case $1 in
    --warn) warn=1; shift ;;
    --require-image) require=1; shift ;;
    --digest) digest=$2; shift 2 ;;
    --image-commit) image_commit=$2; shift 2 ;;
    *) echo "release-check: unknown argument $1" >&2; exit 2 ;;
  esac
done
here=$(cd "$(dirname "$0")" && pwd)
root=$(git rev-parse --show-toplevel) || exit 2
cd "$root"
failures=0
fail() {
  failures=$((failures + 1))
  [ -n "${GITHUB_ACTIONS:-}" ] && [ "$warn" = 0 ] && echo "::error title=Release check::$1"
  echo "FAIL  $1"
}
ok() { echo "ok    $1"; }

version=$(awk -F': *' '$1=="Version"{print $2}' DESCRIPTION)
[ -n "$version" ] || { echo "release-check: no Version in DESCRIPTION" >&2; exit 2; }
tag=v$version

if [ -z "$digest" ]; then
  out=$(python3 -I "$here/registry-image.py" scrumpis/dndsr "$tag"); rc=$?
  if [ "$rc" = 3 ]; then
    [ "$require" = 1 ] && { echo "release-check: scrumpis/dndsr:$tag is not published" >&2; exit 1; }
    echo "release-check: scrumpis/dndsr:$tag is not published, so $tag is not at the release stage; nothing to check"
    exit 0
  fi
  [ "$rc" = 0 ] || { echo "release-check: could not read scrumpis/dndsr:$tag from Docker Hub" >&2; exit 2; }
  digest=${out%% *}
  image_commit=${out#* }
fi
printf '%s' "$digest" | grep -Eq '^sha256:[0-9a-f]{64}$' || { echo "release-check: bad digest '$digest'" >&2; exit 2; }
echo "release-check: $tag, image $digest, built from ${image_commit:--}"

# 1. Versions
grep -q "software-version: \"$version\"" skills/dndsr/SKILL.md && ok "skill software-version $version" || fail "skills/dndsr/SKILL.md is not at software-version $version"
grep -q "^version: $version\$" CITATION.cff && ok "CITATION.cff version $version" || fail "CITATION.cff is not at version $version"
grep -q "^# dndsR $version\$" NEWS.md && ok "NEWS.md has # dndsR $version" || fail "NEWS.md has no '# dndsR $version' heading"
notes=docs/dev/release-notes-$version.md
[ -f "$notes" ] && ok "$notes exists" || fail "$notes is missing"

# 2. Digests and clone commands in what users read
docs=(README.md INSTALL.md docs/tutorials skills/dndsr)
[ -f "$notes" ] && docs+=("$notes")
others=$(grep -rhoE 'sha256:[0-9a-f]{64}' "${docs[@]}" | sort -u | grep -vx "$digest")
if [ -n "$others" ]; then
  fail "user documents name other image digests: $(printf '%s' "$others" | cut -c1-19 | tr '\n' ' ')($(grep -rlE "$(printf '%s' "$others" | paste -sd'|')" "${docs[@]}" | tr '\n' ' '))"
else
  ok "every digest in the user documents is $digest"
fi
for f in README.md INSTALL.md docs/tutorials/getting-started.md skills/dndsr/SKILL.md; do
  grep -q "$digest" "$f" || fail "$f does not name the image $digest"
done
[ -f "$notes" ] && { grep -q "$digest" "$notes" || fail "$notes does not name the image $digest"; }
clones=$(grep -rhoE 'git clone --branch [^ ]+' "${docs[@]}" | sort -u | grep -vx "git clone --branch $tag")
[ -z "$clones" ] && ok "clone commands name $tag" || fail "clone commands name another ref: $(printf '%s' "$clones" | tr '\n' ' ')"

# 3. The image's inputs are this commit's
if [ -z "$image_commit" ] || [ "$image_commit" = - ]; then
  fail "the image has no source commit label, so its inputs cannot be compared"
elif ! git cat-file -e "$image_commit^{commit}" 2>/dev/null; then
  fail "the image's source commit $image_commit is not in this repository (fetch with full history)"
elif ! paths=$("$here/image-inputs.sh" "$image_commit"); then
  fail "the image's source commit $image_commit has no allow-list .dockerignore, so its inputs cannot be compared"
else
  # shellcheck disable=SC2086
  changed=$(git diff --name-only "$image_commit" HEAD -- $paths)
  if [ -z "$changed" ]; then
    ok "image inputs identical between $image_commit and HEAD ($(printf '%s\n' $paths | paste -sd' '))"
  else
    fail "image inputs differ between $image_commit and HEAD: $(printf '%s' "$changed" | head -20 | tr '\n' ' ')"
  fi
fi

# 4. Interim release wording
stale='until the v[0-9]+\.[0-9]+\.[0-9]+ image|digest (is )?added here|is published and its digest|images? built from this version|Status:[^.]*development code|Draft until|not yet (published|released|tagged)|tag.s documents name|\b(TODO|TBD|FIXME)\b'
hits=$(grep -rnE -i "$stale" "${docs[@]}" docs/*.md docs/advisories docs/validation 2>/dev/null)
[ -z "$hits" ] && ok "no interim release wording" || fail "interim release wording: $(printf '%s' "$hits" | cut -c1-160 | head -10 | tr '\n' ' ')"

if [ "$failures" -gt 0 ]; then
  echo "release-check: $failures problem(s) for $tag"
  [ "$warn" = 1 ] && exit 0
  exit 1
fi
echo "release-check: $tag is consistent with $digest"
