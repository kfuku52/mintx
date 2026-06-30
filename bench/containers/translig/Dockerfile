FROM debian:bookworm-slim

ARG TRANSLIG_URL=https://sourceforge.net/projects/transcriptomeassembly/files/TransLiG/TransLiG_1.3.tar.gz/download

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        autoconf \
        automake \
        build-essential \
        ca-certificates \
        curl \
        libboost-all-dev \
        libtool \
        perl \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

RUN curl -L -o /tmp/TransLiG_1.3.tar.gz "$TRANSLIG_URL" \
    && tar -C /opt -xzf /tmp/TransLiG_1.3.tar.gz \
    && cd /opt/TransLiG_1.3 \
    && ./configure --with-boost=/usr \
    && make \
    && chmod +x /opt/TransLiG_1.3/TransLiG \
    && rm -f /tmp/TransLiG_1.3.tar.gz

WORKDIR /work
ENTRYPOINT ["/opt/TransLiG_1.3/TransLiG"]
