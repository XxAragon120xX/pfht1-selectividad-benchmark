#!/bin/bash
#SBATCH --job-name=gnina_rescore
#SBATCH --partition=multi
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --time=02:00:00
#SBATCH --output=gnina_%j.out
#SBATCH --error=gnina_%j.err
cd ~/docking/mendieta_docking/ext_validation
export GNINA=$PWD/gnina
module purge
module load cuda 2>/dev/null || true
python3 rescore_gnina.py
