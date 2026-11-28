FROM continuumio/miniconda3:24.7.1-0

COPY environment.yml /tmp/environment.yml
RUN conda env create -f /tmp/environment.yml && conda clean -afy

COPY . /opt/refanno
RUN /opt/conda/envs/refanno/bin/pip install --no-deps /opt/refanno && rm -rf /opt/refanno/build

ENV PATH=/opt/conda/envs/refanno/bin:$PATH
WORKDIR /data
ENTRYPOINT ["refanno"]
CMD ["--help"]
