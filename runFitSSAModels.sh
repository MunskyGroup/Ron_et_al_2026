#!/bin/bash
# Submit one SLURM job per SSA model: fitSSAModels(n), n = 1..5
#   1 TVandSat, 2 NoTV, 3 NoSat, 4 LinDecay, 5 Mechanistic
# Usage (from the Ron_et_al_2026 repo root, with SSIT cloned at ../SSIT):
#   bash runFitSSAModels.sh          # all five models
#   bash runFitSSAModels.sh 2 4      # only the models listed

MODELS=${@:-1 2 3 4 5}
CPUS=12
MATLAB_MODULE=matlab/2025a   # check the exact name with: module avail matlab

for n in $MODELS; do
    MCMD="addpath(genpath('src'));addpath(genpath('../SSIT'));rng('shuffle');d=pwd;cd('../SSIT');install(0,0,0,1,0,1);cd(d);addpath(genpath('tmpPropensityFunctions'));fitSSAModels(${n});"
    sbatch --job-name=fitSSA${n} --cpus-per-task=${CPUS} \
        --output=logSSA${n}.txt --error=errSSA${n}.txt \
        --wrap="module load ${MATLAB_MODULE}; srun matlab -batch \"${MCMD}\" < /dev/null"
    sleep 60   # stagger starts: jobs share the model library and parameter files
done
