#!/usr/bin/env bash
# The universal Mac app must contain both Intel and Apple Silicon code.
# node-pty is not one fat binary: electron-builder keeps darwin-x64 and
# darwin-arm64 prebuilds side by side (x64ArchFiles). The app executable is fat.
set -euo pipefail

shopt -s nullglob
apps=(electron-out/mac-universal/*.app electron-out/mac/*.app)
if [[ ${#apps[@]} -ne 1 ]]; then
  echo "Expected one .app under electron-out, found ${#apps[@]}: ${apps[*]:-(none)}" >&2
  find electron-out -maxdepth 2 -type d -name '*.app' >&2 || true
  exit 1
fi
app="${apps[0]}"
bin="$app/Contents/MacOS/pipecraft"
if [[ ! -f "$bin" ]]; then
  echo "Missing app executable: $bin" >&2
  exit 1
fi

info="$(lipo -info "$bin")"
echo "$info"
echo "$info" | grep -q x86_64
echo "$info" | grep -q arm64

x64="$(find "$app" -path '*prebuilds/darwin-x64/*' -name 'pty.node' -print -quit)"
arm="$(find "$app" -path '*prebuilds/darwin-arm64/*' -name 'pty.node' -print -quit)"
if [[ -z "$x64" || -z "$arm" ]]; then
  echo "Expert mode pty.node is missing an architecture." >&2
  echo "x64=${x64:-missing}" >&2
  echo "arm64=${arm:-missing}" >&2
  find "$app" -name 'pty.node' >&2 || true
  exit 1
fi

x64info="$(lipo -info "$x64")"
arminfo="$(lipo -info "$arm")"
echo "$x64info"
echo "$arminfo"
echo "$x64info" | grep -q x86_64
echo "$arminfo" | grep -q arm64
echo "Universal app and both pty.node builds are present."
