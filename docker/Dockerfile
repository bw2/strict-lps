# A small image with only strict-lps, built from this repository's source. Build it from the repository root:
#   docker build -f docker/Dockerfile -t weisburd/strict-lps:latest .
# or with `make -C docker build`.

# Compile in the official Rust image, pinned to the Rust version in Cargo.toml so that builds are repeatable
FROM rust:1.87-slim-bookworm AS builder
WORKDIR /strict-lps
COPY Cargo.toml Cargo.lock ./
COPY src src
RUN cargo build --release --locked

# Keep only the binary, on Debian's standard C library. The image keeps bash for pipeline tasks, and gets CA
# certificates so that strict-lps can read gs:// and s3:// files over HTTPS.
FROM debian:bookworm-slim
RUN apt-get update \
    && apt-get install --no-install-recommends --yes ca-certificates \
    && rm -rf /var/lib/apt/lists/*
COPY --from=builder /strict-lps/target/release/strict-lps /usr/local/bin/strict-lps
