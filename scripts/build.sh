#!/usr/bin/env bash
set -euo pipefail

# Build both the zero-dependency native Rust FFI kernel (`libmaxquant_rust_core`)
# and the .NET 8 StartupHook (`MaxQuantTurboHook.dll`), staging them side-by-side.

ROOT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
RUST_DIR="$ROOT_DIR/rust_core"
CS_DIR="$ROOT_DIR/MaxQuantTurboHook"
OUT_DIR="$CS_DIR/bin/Release/net8.0"

echo "=== [1/3] Building & testing native Rust core (rust_core) ==="
cd "$RUST_DIR"
cargo test --release
cargo build --release

echo "=== [2/3] Building .NET 8 StartupHook (MaxQuantTurboHook) ==="
cd "$CS_DIR"
dotnet build MaxQuantTurboHook.csproj -c Release

echo "=== [3/3] Staging native Rust shared library next to MaxQuantTurboHook.dll ==="
mkdir -p "$OUT_DIR"
for lib in "$RUST_DIR/target/release"/libmaxquant_rust_core.{so,dylib} "$RUST_DIR/target/release"/maxquant_rust_core.dll; do
  if [ -f "$lib" ]; then
    cp -f "$lib" "$OUT_DIR/"
    echo "Staged: $OUT_DIR/$(basename "$lib")"
  fi
done

echo "Build complete: $OUT_DIR/MaxQuantTurboHook.dll"
