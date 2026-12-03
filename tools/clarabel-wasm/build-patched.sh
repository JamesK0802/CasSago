#!/bin/sh
set -eu

source_dir=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
# A caller-supplied staging path keeps the Rust build paths reproducible.
mkdir "$1"
scratch=$(CDPATH='' cd -- "$1" && pwd)
mkdir "$scratch/source" "$scratch/wasm"

# Cargo fetches and verifies the registry packages against the original lock.
cargo_cache=${CARGO_HOME:-"$HOME/.cargo"}
for package in clarabel-0.11.1 gemm-f64-0.18.2 faer-0.21.9; do
  for crate in "$cargo_cache"/registry/src/*/"$package"; do
    if [ -d "$crate" ]; then
      cp -R "$crate" "$scratch/${package%-*}"
      break
    fi
  done
  if [ ! -d "$scratch/${package%-*}" ]; then
    echo "Missing $package. Run cargo fetch --target wasm32-unknown-unknown --locked." >&2
    exit 1
  fi
done

(cd "$scratch" && shasum -a 256 -c "$source_dir/upstream-source.sha256")
cp -R "$source_dir"/Cargo.toml "$source_dir"/Cargo.lock "$source_dir"/src "$source_dir"/vendor "$scratch/source"
patch -d "$scratch/clarabel" -p1 < "$source_dir/clarabel-symv.patch"
patch -d "$scratch/clarabel" -p1 < "$source_dir/clarabel-ldlt-updates.patch"
patch -d "$scratch/faer" -p1 < "$source_dir/faer-ldlt-updates.patch"
patch -d "$scratch/gemm-f64" -p1 < "$source_dir/gemm-f64-same-tile-simd.patch"
patch -d "$scratch/source" -p1 < "$source_dir/wasm-patched-lock.patch"
printf '\nclarabel = { path = "../clarabel" }\ngemm-f64 = { path = "../gemm-f64" }\nfaer = { path = "../faer" }\n' >> "$scratch/source/Cargo.toml"
cargo build --manifest-path "$scratch/source/Cargo.toml" --target-dir "$scratch/target" \
    --lib --target wasm32-unknown-unknown --release --locked
wasm-bindgen --target web --out-name clarabel_wasm --out-dir "$scratch/wasm" \
  "$scratch/target/wasm32-unknown-unknown/release/clarabel_wasm.wasm"
