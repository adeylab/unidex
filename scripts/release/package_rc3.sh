#!/bin/bash
set -Eeuo pipefail
# Usage: package_rc3.sh /path/to/qualified/unidex /new/package/directory
[[ $# == 2 ]] || { echo "Usage: $0 NATIVE_BINARY NEW_PACKAGE_DIRECTORY" >&2; exit 2; }
SRC=$(cd "$(dirname "$0")/../.." && pwd -P)
BIN=$(readlink -f "$1")
PKG=$2
[[ -f $BIN && ! -e $PKG && ! -L $PKG ]]
mkdir -p "$PKG/bin"
install -m 755 "$BIN" "$PKG/bin/unidex.real"
install -m 755 "$SRC/scripts/release/unidex_cluster_launcher.sh" "$PKG/bin/unidex"
while IFS= read -r f; do
  [[ -n $f && $f != /* && $f != *../* && -f "$SRC/$f" && ! -L "$SRC/$f" ]]
  install -D -m "$(stat -c %a "$SRC/$f")" "$SRC/$f" "$PKG/$f"
done < "$SRC/scripts/release/rc3_runtime_resources.txt"
for f in LICENSE LICENSE.md COPYING; do
  if [[ -f "$SRC/$f" ]]; then cp "$SRC/$f" "$PKG/$f"; fi
done
(cd "$PKG"; find . -type f ! -name SHA256SUMS -print0 | sort -z | xargs -0 sha256sum > SHA256SUMS; sha256sum -c SHA256SUMS)
