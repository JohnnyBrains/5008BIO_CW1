#!/usr/bin/env bash
# Records software versions for reproducibility. Run from anywhere: bash ~/5008BIO_CW1/scripts/00_record_env.sh
cd ~/5008BIO_CW1 && source ~/bioinfo_env/bin/activate
{ date; lsb_release -d; python --version; pip freeze; mafft --version 2>&1 | head -1; } > "logs/environment_$(date +%F).txt"
echo "Written: logs/environment_$(date +%F).txt"
