#!/bin/bash
# Build the release binary of each KrakenClip revision into $BENCH_DIR/bin/krakenclip-<rev>.
# Needs a clone of the repository at $BENCH_DIR/repo. Usage: build.sh REV [REV ...]
set -euo pipefail
BENCH=${BENCH_DIR:-$(cd "$(dirname "$0")/.." && pwd)}
export CARGO_TARGET_DIR="$BENCH/target"
mkdir -p "$BENCH/bin"
cd "$BENCH/repo"
for rev in "$@"; do
    echo "=== $rev"
    rm -rf "$BENCH/wt-$rev"
    git worktree add -q --detach "$BENCH/wt-$rev" "$rev"
    (cd "$BENCH/wt-$rev" && cargo build --release --locked 2>&1 | tail -3)
    cp "$CARGO_TARGET_DIR/release/krakenclip" "$BENCH/bin/krakenclip-$rev"
    git worktree remove --force "$BENCH/wt-$rev"
    "$BENCH/bin/krakenclip-$rev" --version || true
done
echo BUILD_DONE
