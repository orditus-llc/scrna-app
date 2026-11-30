#!/usr/bin/env bash
# One-time setup on Linux/WSL: installs Miniforge (conda), creates the "scrna" and
# "scrna-ui" environments, and builds the React UI. Safe to re-run; finished steps are skipped.
# Run from anywhere:  bash scripts/setup_linux.sh
# ponytail: environment.yml is a macOS export (appnope, libcxx, mac builds), so we install the
# top-level packages here with the key versions pinned instead of `conda env create -f environment.yml`.
set -euo pipefail
cd "$(dirname "$0")/.."   # work from the project root

# --- 1. Install Miniforge (conda + mamba from conda-forge) into ~/miniforge3 ---
if [ ! -x "$HOME/miniforge3/bin/conda" ]; then
  # Download the installer that matches this CPU (x86_64 or aarch64)
  curl -fsSL -o /tmp/miniforge.sh \
    "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-$(uname -m).sh"
  # Install with no prompts (-b) into ~/miniforge3 (-p)
  bash /tmp/miniforge.sh -b -p "$HOME/miniforge3"
  rm /tmp/miniforge.sh
fi

# --- 2. Load conda into this shell so `conda activate` works inside the script ---
source "$HOME/miniforge3/etc/profile.d/conda.sh"

# --- 3. Add conda to ~/.bashrc so new terminals have it (only once) ---
grep -q "miniforge3/etc/profile.d/conda.sh" ~/.bashrc || conda init bash

# --- 4. Create the "scrna" analysis env (if missing) ---
conda env list | grep -q "^scrna " || conda create -y -n scrna -c conda-forge python=3.11.17

# --- 4b. Install the scanpy stack, Shiny server and pytest into "scrna" ---
# Versions are pinned to validation/expected/reference_summary.json; the reference tests
# fail if these drift (e.g. umap-learn 0.6 changes clustering and breaks on scipy sparse arrays).
conda install -y -n scrna -c conda-forge \
  scanpy=1.11.5 anndata=0.12.19 numpy=2.4.6 scipy=1.17.1 pandas=2.3.3 \
  scikit-learn=1.9.1 statsmodels=0.15.0 umap-learn=0.5.12 pynndescent=0.6.0 \
  leidenalg=0.12.0 python-igraph=1.0.0 numba=0.68.0 h5py=3.16.0 matplotlib=3.10.9 seaborn \
  shiny=1.8.0 uvicorn pytest openpyxl requests pip

# --- 5. Install the pip-only packages into "scrna": cell typing, Census, batch correction, React bridge ---
conda run -n scrna pip install celltypist==1.7.1 harmonypy==2.1.0 shinyreact==0.1.0
# Census (only used to build reference markers) depends on tiledbsoma, which may lack wheels on
# some CPUs (e.g. aarch64); a failure here is a warning, not fatal.
conda run -n scrna pip install cellxgene-census==1.18.0 \
  || echo "WARNING: cellxgene-census failed to install; scripts/build_census_markers.py won't work."

# --- 6. Create the "scrna-ui" env: Node.js, used only to build the React interface ---
if ! conda env list | grep -q "^scrna-ui "; then
  conda create -y -n scrna-ui -c conda-forge nodejs=24
fi

# --- 7. Install the JS dependencies and build the UI into app/www/ ---
conda activate scrna-ui
(cd app && npm ci && npm run build)
conda deactivate

# --- 8. Download the datasets, marker databases, ontology and CellTypist models into data/ ---
for s in download_pbmc3k download_kang_data download_test_data \
         download_marker_db download_cell_ontology download_celltypist_models; do
  conda run -n scrna python "scripts/$s.py"
done
# ponytail: scripts/build_census_markers.py is skipped (slow, large Census query); run it by hand if needed.

# --- 9. Smoke test: confirm the app module imports in the "scrna" env ---
conda run -n scrna python -c "import sys; sys.path.insert(0, 'app'); import app; print('app imports OK')"

echo
echo "Done. To run the app:"
echo "  conda activate scrna"
echo "  shiny run app/app.py      # then open http://127.0.0.1:8000"
