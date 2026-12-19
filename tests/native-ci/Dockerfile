FROM python:3.12-slim-trixie@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates curl g++ make libboost-dev r-base-dev r-bioc-deseq2 r-bioc-edger \
    r-cran-statmod r-cran-seuratobject r-cran-data.table r-cran-cowplot r-cran-digest \
    r-cran-fastmatch r-cran-bh r-cran-rcpp r-bioc-biocparallel && apt-get clean
RUN --mount=type=secret,id=ca,target=/etc/ssl/certs/ca-certificates.crt python -m pip install --no-cache-dir pytest jsonschema anndata==0.11.4 rdata==1.1.0 \
    numpy==2.3.5 pandas==2.2.3 scipy==1.17.0 h5py==3.16.0
WORKDIR /reference
RUN --mount=type=secret,id=ca,target=/etc/ssl/certs/ca-certificates.crt curl -fsSL --retry 3 https://codeload.github.com/alserglab/fgsea/tar.gz/f066f45d644f0be2245abe29db4c6b626e04738e -o fgsea.tar.gz \
    && echo '09081e675fcefb15590bfae1d3e815542c63bb53cc485c6b57efac01f8fdf34c  fgsea.tar.gz' | sha256sum -c - \
    && R CMD INSTALL fgsea.tar.gz
RUN --mount=type=secret,id=ca,target=/etc/ssl/certs/ca-certificates.crt curl -fsSL --retry 3 https://raw.githubusercontent.com/bioc/airway/2e6aed6be4f0d55c36680f57c7f9158e2c4fe202/data/airway.RData -o airway.RData \
    && curl -fsSL --retry 3 https://raw.githubusercontent.com/satijalab/seurat-object/f27c7ac37896b84bd3d71d79bba9994caea9bf56/data/pbmc_small.rda -o pbmc_small.rda \
    && echo '98d05e82867ae4bed92295eb8863ab6c1aa694876f2b29b455c30a559f801cd0  airway.RData' | sha256sum -c - \
    && echo 'b0532db6b5e09e9e2c6d61c880ad31eea96697bb92b4c44bcea3e972d54a1c74  pbmc_small.rda' | sha256sum -c -
WORKDIR /src
ENV HOME=/tmp PYTHONPATH=/src PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
CMD ["bash", "tests/native-ci/check.sh", "/reference", "/report"]
