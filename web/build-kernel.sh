#!/bin/sh
# Builds the WebAssembly kernel and puts it beside the compiled TypeScript,
# and builds the same tests for this machine, which the checks in test/
# compare the kernel with.
set -eu
cd "$(dirname "$0")/.."
cargo build --release --target wasm32-unknown-unknown -p hdsmc-browser
cargo build --release -p hdsmc-tests
mkdir -p web/dist
cp target/wasm32-unknown-unknown/release/hdsmc_browser.wasm web/dist/hdsmc.wasm
