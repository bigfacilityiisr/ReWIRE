FROM condaforge/miniforge3:26.9.4-2

LABEL maintainer="ReWIRE workflow"
LABEL description="Docker environment for the ReWIRE Snakemake bioinformatics workflow"

USER root

RUN apt-get update && apt-get install -y --no-install-recommends \
    bash \
    build-essential \
    ca-certificates \
    curl \
    git \
    procps \
    wget \
    && rm -rf /var/lib/apt/lists/*

RUN conda install -n base -y -c conda-forge -c bioconda python=3.12 snakemake=9.16.3 mamba=2.5.0 && conda clean -afy

RUN mkdir -p /opt/snakemake-conda && \
    chown -R 1000:1000 /opt/snakemake-conda

ENV PATH=/opt/conda/bin:$PATH
ENV CONDA_PKGS_DIRS=/opt/snakemake-conda/pkgs

WORKDIR /workspace

USER ubuntu

CMD ["/bin/bash"]
