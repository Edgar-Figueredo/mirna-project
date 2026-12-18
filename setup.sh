#!/bin/bash

echo "[SETUP] Creating virtual environment..."

python3 -m venv miRNA_env

echo "[SETUP] Activating environment..."
source miRNA_env/bin/activate

echo "[SETUP] Upgrading pip..."
pip install --upgrade pip

echo "[SETUP] Installing dependencies..."
pip install -r requirements.txt
echo "[SETUP] Note: bedtools, R-scape and MAFFT are not installable via pip and are required"
echo "        for parts of the annotation/conservation layers. Install them separately, or use"
echo "        'conda env create -f env/mirscope_conda.yml' instead of this script if conda is"
echo "        available."

echo "[DONE] Environment ready ✔"
echo " Run: source miRNA_env/bin/activate"
echo " Then: python scripts/mirna_super_pipeline.py"

