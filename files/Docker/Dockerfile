FROM mambaorg/micromamba:2.0

USER root
WORKDIR /vcf2gwas

COPY vcf2gwas/environment.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml \
    && micromamba clean --all --yes \
    && rm -f /tmp/environment.yml

ENV PATH="/opt/conda/bin:${PATH}"

COPY . /tmp/vcf2gwas-src
RUN pip install --no-cache-dir --no-deps --no-build-isolation /tmp/vcf2gwas-src \
    && rm -rf /tmp/vcf2gwas-src \
    && vcf2gwas --version

COPY files/Docker/commands.sh /commands.sh
RUN chmod +x /commands.sh

ENTRYPOINT ["/commands.sh"]
