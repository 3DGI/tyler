FROM rust:1.100.1-trixie AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    cmake \
    libsqlite3-dev \
    libtiff-dev \
    pkg-config \
    proj-data \
    sqlite3 \
    wget && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /usr/src/tyler
COPY Cargo.toml Cargo.lock ./
COPY src ./src
COPY cityjson-convert/Cargo.toml ./cityjson-convert/
COPY cityjson-convert/src ./cityjson-convert/src

RUN cargo build --locked --release --package cityjson-convert --bin cjconvert \
    --no-default-features --features proj-bundled,proj-sys/tiff

COPY docker/install-proj-data /tmp/install-proj-data
# Ship the database built with the bundled PROJ library used by cjconvert.
RUN proj_database="$(find target -path '*/out/share/proj/proj.db')" && \
    test -f "$proj_database" && \
    install -Ds target/release/cjconvert /out/cjconvert && \
    sh /tmp/install-proj-data /out/proj && \
    cp -a "$(dirname "$proj_database")/." /out/proj/

FROM debian:trixie-slim
ARG VERSION
LABEL org.opencontainers.image.title="cjconvert" \
    org.opencontainers.image.description="Convert CityJSON to GLB, OBJ, GeoPackage, TSV, and other CityJSON formats." \
    org.opencontainers.image.version=$VERSION \
    org.opencontainers.image.source="https://github.com/3DGI/tyler"

RUN apt-get update && apt-get install -y --no-install-recommends libstdc++6 libtiff6 && \
    rm -rf /var/lib/apt/lists/*

COPY --from=builder /out/proj /usr/local/share/proj
COPY --from=builder /out/cjconvert /usr/local/bin/cjconvert
ENV PROJ_DATA=/usr/local/share/proj
WORKDIR /data
ENTRYPOINT ["cjconvert"]
CMD ["--help"]
