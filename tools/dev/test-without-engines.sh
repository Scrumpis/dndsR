#!/usr/bin/env bash
# Tests tools/dev/without-engines.sh on small fixtures: engines hidden, every other command kept,
# PATH order kept, and the command's exit status returned. Seconds; no R. Run by tools/dev/check.sh.
set -u
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
pass=0 failed=0
ok() { pass=$((pass + 1)); printf 'ok    %s\n' "$1"; }
no() { failed=$((failed + 1)); printf 'FAIL  %s\n' "$1"; }
tool() { mkdir -p "$1"; printf '#!/bin/sh\necho %s\n' "$3" >"$1/$2"; chmod +x "$1/$2"; }
wrap() { PATH="$1:/usr/bin:/bin" "$here/without-engines.sh" "${@:2}"; }

# Two directories whose names differ only by "/" and "_": one has DIAMOND, the other does not.
tool "$tmp/a_b" diamond engine; tool "$tmp/a_b" helper first
tool "$tmp/a/b" extra-tool kept; tool "$tmp/a/b" helper second
p="$tmp/a_b:$tmp/a/b"
[ -z "$(wrap "$p" sh -c 'command -v diamond')" ] && ok "diamond hidden" || no "diamond still found"
[ "$(wrap "$p" extra-tool)" = kept ] && ok "tool in a similarly named directory kept" || no "tool in a similarly named directory lost"
[ "$(wrap "$p" helper)" = first ] && ok "PATH order kept (first directory wins)" || no "PATH order changed"
[ "$(wrap "$tmp/a/b:$tmp/a_b" helper)" = second ] && ok "PATH order kept, reversed" || no "PATH order changed, reversed"
# The same directory listed twice, as in the image's PATH.
[ "$(wrap "$tmp/a_b:$tmp/a/b:$tmp/a_b" helper)" = first ] && ok "a repeated directory is used once" || no "a repeated directory failed"
# Engines are hidden wherever they are, and the exit status comes back unchanged.
tool "$tmp/c" mafft engine; tool "$tmp/c" hyphy engine
[ -z "$(wrap "$tmp/c:$p" sh -c 'command -v mafft; command -v hyphy')" ] && ok "mafft and hyphy hidden" || no "an engine still found"
wrap "$p" sh -c 'exit 37'; [ $? -eq 37 ] && ok "exit status returned" || no "exit status changed"

echo "$pass passed, $failed failed"
[ "$failed" -eq 0 ]
