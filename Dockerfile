FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive

RUN apt-get update && apt-get install -y --no-install-recommends \
    bash ca-certificates curl unzip gawk \
    r-base r-cran-data.table r-cran-r.utils shellcheck \
    && rm -rf /var/lib/apt/lists/*

# Pin PLINK 2.00a6 (AVX2), GCTA 1.94.1, and GCTB 2.01
RUN mkdir -p /opt/bin && \
    curl -fsSL https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_avx2_20241114.zip -o /tmp/plink2.zip && \
    unzip -q /tmp/plink2.zip -d /opt/bin && rm /tmp/plink2.zip && \
    curl -fsSL https://yanglab.westlake.edu.cn/software/gcta/bin/gcta-1.94.1-linux-kernel-3-x86_64.zip -o /tmp/gcta.zip && \
    unzip -q /tmp/gcta.zip -d /tmp/gcta && \
    cp /tmp/gcta/*/gcta64 /opt/bin/gcta64 && rm -rf /tmp/gcta* && \
    curl -fsSL https://cnsgenomics.com/software/gctb/download/gctb_2.01_Linux.zip -o /tmp/gctb.zip && \
    unzip -q /tmp/gctb.zip -d /tmp/gctb && \
    cp /tmp/gctb/*/gctb /opt/bin/gctb && rm -rf /tmp/gctb* && \
    chmod +x /opt/bin/*

ENV PATH="/opt/bin:${PATH}"

WORKDIR /workspace
COPY . /workspace

CMD ["bash", "tests/test_pipeline.sh"]
