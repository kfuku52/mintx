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
    && cp /usr/share/misc/config.guess build-aux/config.guess \
    && cp /usr/share/misc/config.sub build-aux/config.sub \
    && boost_cv_lib_version=1_74 ./configure --with-boost=/usr \
    && make \
    && chmod -R a+rX /opt/TransLiG_1.3 \
    && rm -f /tmp/TransLiG_1.3.tar.gz

WORKDIR /work
ENTRYPOINT ["/opt/TransLiG_1.3/TransLiG"]
