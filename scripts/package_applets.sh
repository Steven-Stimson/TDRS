#!/usr/bin/env bash
# Build the release binary and refresh the multicall applet entry points.
set -euo pipefail
ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
DIST=${1:-$ROOT/bin}
cd "$ROOT"
cargo build --release --locked
mkdir -p "$DIST"
install -m755 "$ROOT/target/release/tdrs-cli" "$DIST/tdrs-cli"
# install instead of ln -f: NFS hardlink replacement can yield stale file handles.
for applet in tdrs TDRS TDRS.LongOrfs TDRS.Predict TransDecoder TransDecoder.LongOrfs TransDecoder.Predict; do
  install -m755 "$ROOT/target/release/tdrs-cli" "$DIST/$applet"
done
rm -f "$DIST/SHA256SUMS"
sha256sum "$DIST"/* | tee "$DIST/SHA256SUMS"
"$DIST/TDRS" --version
"$DIST/TransDecoder" --version
for applet in TDRS.LongOrfs TransDecoder.LongOrfs TDRS.Predict TransDecoder.Predict; do
  "$DIST/$applet" -h >/dev/null 2>&1 || test $? = 255
done
echo APPLET_PACKAGE_OK
