FROM mambaorg/micromamba:1.5.10

LABEL maintainer="Mahnoor Saleem"
LABEL description="PhageVerse: End-to-End Bacteriophage Genomics & Therapeutic Safety Pipeline"
LABEL version="1.0.0"

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
    procps curl wget git && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /opt/phageverse
COPY . /opt/phageverse/

RUN micromamba create -y -n phageverse -c conda-forge -c bioconda \
    python=3.10 \
    fastp \
    fastqc \
    rasusa \
    spades \
    quast \
    checkv \
    seqkit \
    samtools \
    pharokka \
    kraken2 \
    blast \
    skani \
    ncbi-amrfinderplus \
    multiqc \
    prodigal \
    pandas \
    biopython \
    pyarrow && \
    micromamba run -n phageverse pip install --no-cache-dir taxmyphage && \
    micromamba run -n phageverse amrfinder -u && \
    micromamba clean --all --yes

RUN chmod +x /opt/phageverse/*.sh && \
    ln -sf /opt/phageverse/run_all.sh /opt/conda/envs/phageverse/bin/phageverse

ENV PATH="/opt/conda/envs/phageverse/bin:${PATH}"

ENTRYPOINT ["phageverse"]
CMD ["--help"]
