# Pinned so that the image can be reproduced
FROM mambaorg/micromamba:debian12-slim@sha256:bd7f1077166c1c71e9375a0e54835f151d5f216b96301b75f888c53c46d8e78b AS build
USER root
COPY environment.yml /tmp/
RUN micromamba create -y -p /opt/env -f /tmp/environment.yml && \
    cd /opt/env && \
    rm -rf x86_64-conda-linux-gnu lib/gcc libexec/gcc \
           include share/doc share/man share/locale share/gir-1.0 \
           lib/jvm/jmods lib/jvm/lib/src.zip && \
    find . -type f \( -name '*.a' -o -name '*.pyc' -o -name '*.hpp' \) -delete

FROM debian:12-slim@sha256:e67eeead736ff7bbe258ef088bff683635c561b1fcfefad0806c1df4ab49ce0e
LABEL org.opencontainers.image.source=https://github.com/ATpoint/atac_chip_preprocess
RUN apt-get update && \
    apt-get install -y --no-install-recommends procps tzdata && \
    rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/env /opt/env
ENV PATH=/opt/env/bin:$PATH JAVA_HOME=/opt/env/lib/jvm LC_ALL=C.UTF-8
