FROM ubuntu:22.04

LABEL maintainer="Afonso M. Bravo"
LABEL description="2FAST2Q: counts sequence occurrences in fastq files"

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
       python3 python3-pip python3-venv python3-distutils procps curl ca-certificates python3-tk \
    && rm -rf /var/lib/apt/lists/*

# Installs 2FAST2Q from this copy of the repository, so the image always matches its source.
COPY . /tmp/2FAST2Q
RUN python3 -m pip install --no-cache-dir --upgrade pip \
    && python3 -m pip install --no-cache-dir /tmp/2FAST2Q \
    && rm -rf /tmp/2FAST2Q

WORKDIR /data
ENTRYPOINT ["/bin/bash"]
CMD []
