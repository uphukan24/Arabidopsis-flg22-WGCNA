#!/usr/bin/env bash
# Optional one-time setup. Requires Miniforge/Conda to be installed.
# Run: bash 00_setup_homer.sh
set -euo pipefail

ENV_NAME="${HOMER_ENV:-homer_env}"
command -v conda >/dev/null || {
    echo "Install Miniforge (https://conda-forge.org/download/) first." >&2
    exit 1
}
# Make conda activate available to this non-interactive shell.
source "$(conda info --base)/etc/profile.d/conda.sh"
if conda list -n "$ENV_NAME" >/dev/null 2>&1; then
    echo "Using existing environment: $ENV_NAME"
else
    conda create -n "$ENV_NAME" -c conda-forge -c bioconda \
        --strict-channel-priority 'homer=5.1' bedtools samtools python -y
fi
conda activate "$ENV_NAME"

# Known HOMER 5.1 / Perl 5.44 report-generation compatibility issue.
# Apply the same minimal correction used for the analysis, only if needed.
LOGO_PM="$CONDA_PREFIX/share/homer/bin/HomerSVGLogo.pm"
if [[ -f "$LOGO_PM" ]] && grep -q 'return[[:space:]]\$plotXY(' "$LOGO_PM"; then
    if [[ ! -e "$LOGO_PM.bak" ]]; then
        cp -p "$LOGO_PM" "$LOGO_PM.bak"
    fi
    perl -pi -e 's/return\s+\$plotXY\(/return plotXY(/g' "$LOGO_PM"
fi

perl -c "$(command -v compareMotifs.pl)"
perl -c "$(command -v findKnownMotifs.pl)"
conda list homer
bedtools --version
samtools --version | sed -n '1p'
python3 --version
echo "Setup complete. For subsequent scripts: conda activate $ENV_NAME"
