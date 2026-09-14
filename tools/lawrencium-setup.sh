#!/bin/bash
# One-time Lawrencium setup. Paste this file to the cluster and run it on a LOGIN node:
#   bash lawrencium-setup.sh
# It is idempotent: safe to run again after a `git pull`.
set -euo pipefail

REPO="${REPO:-git@github.com:heathermacgregor/ampliconflow.git}"
WORK="${WORK:-$HOME/amplicon}"
ENV_NAME="${ENV_NAME:-ampliconflow}"

echo "== 1/4 code =="
mkdir -p "$WORK"
# Name the key explicitly: a cluster ~/.ssh/config may offer another identity and never
# offer this one. `core.sshCommand` keeps later pulls working the same way.
SSH_CMD="ssh -i $HOME/.ssh/id_ed25519 -o IdentitiesOnly=yes"
if [ -d "$WORK/ampliconflow/.git" ]; then
  git -C "$WORK/ampliconflow" -c core.sshCommand="$SSH_CMD" pull --ff-only
else
  GIT_SSH_COMMAND="$SSH_CMD" git clone "$REPO" "$WORK/ampliconflow" || {
    echo >&2
    echo "clone failed. The repo is private, so this machine's SSH key must be a deploy key." >&2
    echo "  1. run: bash lawrencium-github-key.sh" >&2
    echo "  2. send the printed line to Clade, who adds it to the repo" >&2
    echo "  3. re-run this script" >&2
    exit 1
  }
  git -C "$WORK/ampliconflow" config core.sshCommand "$SSH_CMD"
fi

echo "== 2/4 conda =="
if ! command -v conda >/dev/null 2>&1; then
  if [ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]; then
    # shellcheck disable=SC1091
    source "$HOME/miniconda3/etc/profile.d/conda.sh"
  else
    echo "conda not found. Install miniconda in \$HOME, then re-run:" >&2
    echo "  wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh" >&2
    echo "  bash Miniconda3-latest-Linux-x86_64.sh -b -p \$HOME/miniconda3" >&2
    exit 1
  fi
fi
eval "$(conda shell.bash hook)"

echo "== 3/4 environment =="
if ! conda env list | awk '{print $1}' | grep -qx "$ENV_NAME"; then
  conda create -y -n "$ENV_NAME" -c conda-forge python=3.12 pip
fi
conda activate "$ENV_NAME"
# [publish] brings pyarrow, which the parquet table stage and `ampflow publish` both need;
# without it a run fails at the table step with "parquet output needs pyarrow".
pip install -e "${WORK}/ampliconflow[publish]"
# vsearch into the same env, so the worker finds it without a module load
conda install -y -c bioconda -c conda-forge vsearch

echo "== 4/5 dada2 (optional, for --engine dada2) =="
CONDA_BASE="$(conda info --base)"
DADA2_ENV="${DADA2_ENV:-dada2}"
if [ "${SKIP_DADA2:-0}" = "1" ]; then
  echo "  skipped (SKIP_DADA2=1)"
elif conda env list | awk '{print $1}' | grep -qx "$DADA2_ENV"; then
  echo "  env $DADA2_ENV present"
else
  echo "  creating $DADA2_ENV (bioconductor-dada2; slow, one time)"
  if command -v mamba >/dev/null 2>&1; then
    mamba create -y -n "$DADA2_ENV" -c conda-forge -c bioconda bioconductor-dada2 ||
      echo "  WARNING: dada2 env creation failed; --engine dada2 will not work" >&2
  else
    conda create -y -n "$DADA2_ENV" -c conda-forge -c bioconda bioconductor-dada2 ||
      echo "  WARNING: dada2 env creation failed; --engine dada2 will not work" >&2
  fi
fi
DADA2_RSCRIPT="$CONDA_BASE/envs/$DADA2_ENV/bin/Rscript"

echo "== 5/5 check =="
ampflow --version
vsearch --version | head -1
python -c "import pyarrow; print('pyarrow', pyarrow.__version__)"
if [ -x "$DADA2_RSCRIPT" ]; then
  printf 'dada2: '
  "$DADA2_RSCRIPT" -e "cat(as.character(packageVersion('dada2')), '\n')" || true
else
  echo "dada2: not installed (--engine dada2 unavailable)"
fi
echo
echo "conda prefix for --activate: $CONDA_BASE"
echo "dada2 Rscript for a publication run: $DADA2_RSCRIPT"
echo "emit a batch with:  bash $WORK/ampliconflow/tools/lawrencium-run-batch.sh"
