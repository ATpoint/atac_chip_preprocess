FROM mambaorg/micromamba:debian12-slim AS build
USER root
COPY environment.yml /tmp/
RUN micromamba create -y -p /opt/env -f /tmp/environment.yml && \
    cd /opt/env && \
    rm -rf x86_64-conda-linux-gnu lib/gcc libexec/gcc \
           include share/doc share/man share/locale share/gir-1.0 \
           lib/jvm/jmods lib/jvm/lib/src.zip && \
    find . -type f \( -name '*.a' -o -name '*.pyc' -o -name '*.hpp' \) -delete

FROM debian:12-slim
RUN apt-get update && \
    apt-get install -y --no-install-recommends procps tzdata && \
    rm -rf /var/lib/apt/lists/*
COPY --from=build /opt/env /opt/env
ENV PATH=/opt/env/bin:$PATH JAVA_HOME=/opt/env/lib/jvm LC_ALL=C.UTF-8
