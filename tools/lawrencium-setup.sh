#!/bin/bash
# One-time Lawrencium setup. Paste this file to the cluster and run it on a LOGIN node:
#   bash lawrencium-setup.sh
#
# It is idempotent: every step checks for what it needs and skips what is already there,
# so it is safe to re-run after a `git pull`.
#
# What it installs, and the check that skips it:
#   1. the repo                - git clone, or a fast-forward pull
#   2. conda                   - found on PATH, or sourced from ~/miniconda3
#   3. the ampliconflow env    - env exists; package + [publish] import; vsearch on PATH
#   4. the dada2 env           - env exists and `dada2` loads under its Rscript
#   5. poppler                 - `pdftotext` on PATH (enrich publications parses PDFs)
#   6. tree tools              - `mafft` and `fasttree` on PATH (the release's alignment
#                                and phylogeny; without them a release carries a table and
#                                no tree, and says so)
#   7. a check                 - prints every version, plus the Rscript the worker needs
#
# Knobs: REPO, WORK, ENV_NAME, DADA2_ENV, SKIP_DADA2=1, SKIP_PDF=1, SKIP_TREE=1,
# AMPFLOW_REINSTALL=1
# (the last one forces the pip install, for when pyproject dependencies have changed).
set -euo pipefail

REPO="${REPO:-git@github.com:heathermacgregor/ampliconflow.git}"
WORK="${WORK:-$HOME/amplicon}"
ENV_NAME="${ENV_NAME:-ampliconflow}"
DADA2_ENV="${DADA2_ENV:-dada2}"

have_env() {  # have_env <name> -> 0 when that conda env exists
  conda env list | awk '{print $1}' | grep -qx "$1"
}

echo "== 1/6 code =="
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

echo "== 2/6 conda =="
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
CONDA_BASE="$(conda info --base)"
# mamba solves the bioconda environments much faster; fall back to conda when absent.
if command -v mamba >/dev/null 2>&1; then CREATE=(mamba create -y); INSTALL=(mamba install -y)
else CREATE=(conda create -y); INSTALL=(conda install -y); fi

echo "== 3/6 environment: $ENV_NAME =="
if have_env "$ENV_NAME"; then
  echo "  env present"
else
  echo "  creating $ENV_NAME"
  "${CREATE[@]}" -n "$ENV_NAME" -c conda-forge python=3.12 pip
fi
conda activate "$ENV_NAME"

# The package itself. `[publish]` brings pyarrow, which the parquet table stage and
# `ampflow publish` both need; without it a run fails at the table step with
# "parquet output needs pyarrow". Skipped when the package already imports, unless
# AMPFLOW_REINSTALL=1 (use that after a pull that changed pyproject dependencies).
if [ "${AMPFLOW_REINSTALL:-0}" != "1" ] && python -c "import ampliconflow, pyarrow" >/dev/null 2>&1; then
  echo "  package present (set AMPFLOW_REINSTALL=1 to reinstall)"
else
  pip install -e "${WORK}/ampliconflow[publish]"
fi

# vsearch is an external tool, not a Python dependency: put it in the same env so the
# worker finds it without a module load.
if command -v vsearch >/dev/null 2>&1; then
  echo "  vsearch present: $(vsearch --version | head -1)"
else
  "${INSTALL[@]}" -c bioconda -c conda-forge vsearch
fi

# poppler gives `pdftotext`, which `enrich publications` uses to read a paper's PDF.
if [ "${SKIP_PDF:-0}" = "1" ]; then
  echo "== 4/6 poppler == skipped (SKIP_PDF=1)"
elif command -v pdftotext >/dev/null 2>&1; then
  echo "== 4/6 poppler == present: $(pdftotext -v 2>&1 | head -1)"
else
  echo "== 4/6 poppler == installing (pdftotext)"
  "${INSTALL[@]}" -c conda-forge poppler
fi

echo "== 5/6 dada2 (for --engine dada2) =="
DADA2_RSCRIPT="$CONDA_BASE/envs/$DADA2_ENV/bin/Rscript"
if [ "${SKIP_DADA2:-0}" = "1" ]; then
  echo "  skipped (SKIP_DADA2=1)"
elif have_env "$DADA2_ENV" && [ -x "$DADA2_RSCRIPT" ] &&
     "$DADA2_RSCRIPT" -e "library(dada2)" >/dev/null 2>&1; then
  echo "  env $DADA2_ENV present, dada2 loads"
else
  if have_env "$DADA2_ENV"; then
    echo "  env $DADA2_ENV present but dada2 does not load; adding bioconductor-dada2"
    "${INSTALL[@]}" -n "$DADA2_ENV" -c conda-forge -c bioconda bioconductor-dada2 ||
      echo "  WARNING: dada2 install failed; --engine dada2 will not work" >&2
  else
    echo "  creating $DADA2_ENV (bioconductor-dada2; slow, one time)"
    "${CREATE[@]}" -n "$DADA2_ENV" -c conda-forge -c bioconda bioconductor-dada2 ||
      echo "  WARNING: dada2 env creation failed; --engine dada2 will not work" >&2
  fi
fi

# mafft aligns the ASVs and fasttree builds the tree; both are external tools, like vsearch.
if [ "${SKIP_TREE:-0}" = "1" ]; then
  echo "== tree tools == skipped (SKIP_TREE=1)"
elif command -v mafft >/dev/null 2>&1 && command -v fasttree >/dev/null 2>&1; then
  echo "== tree tools == present: $(mafft --version 2>&1 | head -1), $(fasttree -help 2>&1 | head -1)"
else
  echo "== tree tools == installing (mafft, fasttree)"
  "${INSTALL[@]}" -n "$ENV_NAME" -c bioconda -c conda-forge mafft fasttree ||
    echo "  WARNING: mafft/fasttree install failed; releases will carry a table without a tree" >&2
fi

echo "== check =="
ampflow --version
vsearch --version | head -1
python -c "import pyarrow; print('pyarrow', pyarrow.__version__)"
command -v pdftotext >/dev/null 2>&1 && pdftotext -v 2>&1 | head -1 || echo "pdftotext: absent"
command -v mafft >/dev/null 2>&1 && mafft --version 2>&1 | head -1 || echo "mafft: absent (no tree in the release)"
command -v fasttree >/dev/null 2>&1 && fasttree -help 2>&1 | head -1 || echo "fasttree: absent (no tree in the release)"
if [ -x "$DADA2_RSCRIPT" ]; then
  printf 'dada2: '
  "$DADA2_RSCRIPT" -e "cat(as.character(packageVersion('dada2')), '\n')" 2>/dev/null || echo "Rscript present, dada2 not loadable"
else
  echo "dada2: not installed (--engine dada2 unavailable)"
fi
echo
echo "conda prefix for --activate: $CONDA_BASE"
echo "emit a batch with:  conda activate $ENV_NAME && bash $WORK/ampliconflow/tools/lawrencium-run-batch.sh"
echo "for a publication run: ENGINE=dada2 DADA2_RSCRIPT=$DADA2_RSCRIPT bash $WORK/ampliconflow/tools/lawrencium-run-batch.sh"
