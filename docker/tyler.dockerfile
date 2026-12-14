FROM rust:1.100.1-trixie AS builder

USER root

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    ca-certificates \
    cmake \
    libsqlite3-dev \
    pkg-config \
    libproj-dev \
    proj-data \
    unzip \
    wget \
    sqlite3 && \
    rm -rf /var/lib/apt/lists/*

COPY docker/install-proj-data /tmp/install-proj-data
RUN sh /tmp/install-proj-data /usr/local/share/proj

WORKDIR /usr/src/tyler
COPY Cargo.toml Cargo.lock ./
COPY cityjson-convert ./cityjson-convert
COPY src ./src

RUN --mount=type=cache,target=/usr/src/tyler/target cargo install --locked --features proj-system --path .

COPY docker/strip-docker-image-export ./
RUN rm -rf /export
RUN mkdir /export && \
    bash ./strip-docker-image-export \
    -v \
    -d /export \
    -f /usr/local/share/proj/proj.db \
    -f /usr/local/cargo/bin/tyler

FROM debian:trixie-slim
ARG VERSION
LABEL org.opencontainers.image.authors="Balázs Dukai <balazs.dukai@3dgi.nl>"
LABEL org.opencontainers.image.vendor="3DGI"
LABEL org.opencontainers.image.title="tyler"
LABEL org.opencontainers.image.description="Create tiles from 3D city objects encoded as CityJSON."
LABEL org.opencontainers.image.version=$VERSION
LABEL org.opencontainers.image.license="(APACHE-2.0 AND GPL-3 AND AGPL-3)"

RUN apt-get update && apt-get install -y --no-install-recommends \
    libc6 \
    libproj-dev \
    && rm -rf /var/lib/apt/lists/*
COPY --from=builder /usr/local/share/proj /usr/local/share/proj
COPY --from=builder /export/usr/local/cargo/bin/tyler /usr/local/bin/tyler

# Update library links
RUN ldconfig
CMD ["tyler"]
