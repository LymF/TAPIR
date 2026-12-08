FROM condaforge/miniforge3:latest

LABEL maintainer="Lucas Melo <lucasmelobiomed@gmail.com>"
LABEL description="TAPIR - Transcriptome Assembly Pipeline for Identification of RNA viruses"
LABEL version="2.0.0"

# Install build tools needed to compile Python C extensions
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    && rm -rf /var/lib/apt/lists/*

# Install all bioinformatics tools via mamba (faster solver, bioconda pre-configured)
RUN mamba install -y -c conda-forge -c bioconda \
    python=3.11 \
    fastp \
    bowtie2 \
    bowtie \
    samtools \
    seqkit \
    velvet \
    perl-velvetoptimiser \
    spades \
    megahit \
    mmseqs2 \
    && mamba clean -afy

# Install TAPIR from this source tree (not PyPI, which may lag behind)
COPY . /opt/tapir
RUN pip install --no-cache-dir /opt/tapir

# Create working directory for user data
WORKDIR /data

ENTRYPOINT ["tapir"]
CMD ["--help"]
