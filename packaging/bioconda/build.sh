#!/bin/bash
set -euxo pipefail

# Licenses of the vendored Rust dependencies, shipped with the package.
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

# The workspace also holds the Python bindings; install the CLI crate only.
cargo install --no-track --locked --verbose --root "${PREFIX}" --path .
