FROM rust:1.86-alpine3.21 AS builder

WORKDIR /app

# gcc builds the bundled mimalloc allocator.
RUN apk add --no-cache musl-dev libc-dev gcc

# The workspace also has the `python` member: its manifest and a stub source
# are needed so `cargo fetch` can resolve the lockfile.
COPY Cargo.toml Cargo.lock ./
COPY python/Cargo.toml python/Cargo.toml
RUN mkdir -p src benches python/src && \
    printf 'fn main() {}\n' > src/main.rs && \
    printf '\n' > src/lib.rs && \
    printf '\n' > python/src/lib.rs && \
    printf 'fn main() {}\n' > benches/parsing_benchmark.rs && \
    printf 'fn main() {}\n' > benches/pipeline_benchmark.rs && \
    cargo fetch --locked && \
    rm -rf src benches python

COPY . .

RUN cargo build --release --locked

FROM alpine:3.21

WORKDIR /app
COPY --from=builder /app/target/release/krakenclip /app/krakenclip

ENTRYPOINT ["/app/krakenclip"]
CMD ["--help"] 