#!/usr/bin/env bash
#SBATCH --job-name=checkgm-s16pred
#SBATCH --partition=normal
#SBATCH --exclude=barley-01,oat-03
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=03:00:00
#SBATCH --output=/home/classes/bios/270/khoa/meta2/project/logs/s16_loso_predictions_B_%j.out
set -euo pipefail
export CHECKGM_PROJECT=/home/classes/bios/270/khoa/meta2/project
/home/classes/bios/270/khoa/envs/refmb/bin/python -W ignore $CHECKGM_PROJECT/scripts/s16_loso_predictions_B.py && echo S16PRED_DONE
