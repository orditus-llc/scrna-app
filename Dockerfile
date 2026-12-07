# Build:  docker build -t scrna-app .
# Run:    docker run -d --name scrna-app --restart unless-stopped \
#           -p 8002:8000 --memory 12g --cpus 4 scrna-app
# Open:   http://<server-ip>:8002
# Update: git pull && docker build -t scrna-app . && docker rm -f scrna-app && (run command above)
# Logs:   docker logs -f scrna-app
# ponytail: caps keep heavy runs from starving the public apps on the same server (8 cores, no swap).
# ponytail: PUBLIC on port 8002 with no login and plain http, accepted for internal testing.
#   Anyone who finds the port can use it and upload data. Before real or unpublished data,
#   put it behind the nginx container with basic auth + HTTPS, or restrict the port to known IPs.

# --- Stage 1: build the React interface into app/www/ ---
FROM node:24-bookworm-slim AS ui
WORKDIR /ui
COPY app/package.json app/package-lock.json ./
RUN npm ci
COPY app/ ./
RUN npm run build

# --- Stage 2: the Python app ---
FROM mambaorg/micromamba:2.0.5
USER root
RUN mkdir /srv/scrna && chown $MAMBA_USER:$MAMBA_USER /srv/scrna
USER $MAMBA_USER
WORKDIR /srv/scrna

# Same pins as scripts/setup_linux.sh (environment.yml is a macOS export and won't build on Linux).
RUN micromamba install -y -n base -c conda-forge \
      python=3.11.17 \
      scanpy=1.11.5 anndata=0.12.19 numpy=2.4.6 scipy=1.17.1 pandas=2.3.3 \
      scikit-learn=1.9.1 statsmodels=0.15.0 umap-learn=0.5.12 pynndescent=0.6.0 \
      leidenalg=0.12.0 python-igraph=1.0.0 numba=0.68.0 h5py=3.16.0 matplotlib=3.10.9 seaborn \
      shiny=1.8.0 uvicorn openpyxl requests pip \
 && micromamba clean -afy
ARG MAMBA_DOCKERFILE_ACTIVATE=1
RUN pip install --no-cache-dir celltypist==1.7.1 harmonypy==2.1.0 shinyreact==0.1.0
# ponytail: cellxgene-census skipped, only scripts/build_census_markers.py uses it.

# Demo datasets, marker databases, ontology, CellTypist models -> data/ (cached layer).
# ponytail: test-data downloads skipped, only the tests use them.
# Some download scripts import scrna_analysis, so copy it first.
# ponytail: any scrna_analysis change re-runs the downloads; copy only the imported modules if builds get slow.
COPY --chown=$MAMBA_USER:$MAMBA_USER scrna_analysis/ scrna_analysis/
COPY --chown=$MAMBA_USER:$MAMBA_USER scripts/ scripts/
# Runs every scripts/download_*.py except test-data ones, so a new/removed script needs no edit here.
RUN for s in scripts/download_*.py; do \
      case "$s" in *test*) continue ;; esac; \
      python "$s" || exit 1; done

COPY --chown=$MAMBA_USER:$MAMBA_USER app/ app/
COPY --from=ui --chown=$MAMBA_USER:$MAMBA_USER /ui/www/ app/www/

EXPOSE 8000
CMD ["shiny", "run", "app/app.py", "--host", "0.0.0.0", "--port", "8000"]
