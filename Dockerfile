# Multi-stage build for RustySpector + runtime bioinformatics dependencies
FROM rust:1.85-bookworm AS builder

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release

FROM continuumio/miniconda3:24.9.2-0

RUN conda install -y -n base -c conda-forge -c bioconda \
        minimap2>=2.15 \
        samtools>=1.9 \
        flye>=2.9 \
    && conda clean -afy

COPY --from=builder /build/target/release/rustyspector /usr/local/bin/rustyspector
COPY --from=builder /build/target/release/rustyspector-correct /usr/local/bin/rustyspector-correct

ENTRYPOINT ["rustyspector"]
