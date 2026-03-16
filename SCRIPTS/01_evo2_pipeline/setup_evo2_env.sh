#!/bin/bash

# --- CONFIGURATION ---
ENV_NAME="evo2_env"
PYTHON_VERSION="3.10" # Safe choice for compatibility
CUDA_VERSION="12.1"   # Required for L40S FlashAttention

echo "Creating Conda Environment: $ENV_NAME..."

# 1. Create Base Environment
# We install nvcc (cuda-nvcc) because FlashAttention needs to compile against it
conda create -n $ENV_NAME python=$PYTHON_VERSION -y
source activate $ENV_NAME

# 2. Install PyTorch (CUDA 12.1)
echo "Installing PyTorch..."
conda install pytorch torchvision torchaudio pytorch-cuda=$CUDA_VERSION -c pytorch -c nvidia -y

# 3. Install Build Tools (Required for FlashAttention)
echo "Installing Build Tools..."
conda install -c conda-forge ninja packaging -y
# Ensure we have the CUDA compiler in the path for the pip installs below
conda install -c nvidia cuda-nvcc -y

# 4. Install Flash Attention 2
# This is the most critical step for L40S. We force the build from source 
# to ensure it matches the L40S architecture (sm_89).
echo "Installing Flash Attention 2 (This may take 5-10 minutes)..."
export CUDA_HOME=$CONDA_PREFIX
pip install flash-attn --no-build-isolation

# 5. Install Transformer Engine (Crucial for FP8 on L40S)
echo "Installing Transformer Engine..."
pip install git+https://github.com/NVIDIA/TransformerEngine.git@stable

# 6. Install Evo 2 and Helpers
echo "Installing Evo 2 Library..."
# Note: 'evo2' is the package for the 7B/40B models. 'evo-model' is for the older v1.
pip install evo2

# 7. Install Data Handling Libraries
echo "Installing Helper Libraries..."
pip install pyfaidx scipy pandas tqdm

echo "------------------------------------------------"
echo "Environment Setup Complete!"
echo "Activate with: conda activate $ENV_NAME"
echo "------------------------------------------------"
