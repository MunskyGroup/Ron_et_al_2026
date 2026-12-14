#!/bin/bash
# Submit one SLURM job per SSA model: fitSSAModels(n), n = 1..5
#   1 TVandSat, 2 NoTV, 3 NoSat, 4 LinDecay, 5 Mechanistic
# Usage (from the Ron_et_al_2026 repo root, with SSIT cloned at ../SSIT):
#   bash runFitSSAModels.sh          # all five models
#   bash runFitSSAModels.sh 2 4      # only the models listed

MODELS=${@:-1 2 3 4 5}
CPUS=12
MATLAB_MODULE=matlab/2025a   # check the exact name with: module avail matlab
BLAS_MODULE=openblas/0.3.7   # provides cblas.h / libopenblas for SSIT's FSP mex (expokitC)

# The openblas module does not put cblas.h on the compiler include path, so
# locate it (from the module's root/library variables) and export CPATH and
# LIBRARY_PATH, which gcc (and hence mex) reads. Runs inside each job after
# the module is loaded; prints what it found to the job's log.
BLAS_SETUP='for d in ${OPENBLAS_ROOT:+$OPENBLAS_ROOT/lib} ${OPENBLAS_DIR:+$OPENBLAS_DIR/lib} ${OPENBLAS_HOME:+$OPENBLAS_HOME/lib} $(echo "$CPATH:$C_INCLUDE_PATH:$LIBRARY_PATH:$LD_LIBRARY_PATH" | tr ":" " "); do r=${d%/lib*}; r=${r%/include*}; for c in "$r/include" "$r/include/openblas" "$d"; do if [ -f "$c/cblas.h" ]; then export CPATH="$c${CPATH:+:$CPATH}"; export LIBRARY_PATH="$r/lib:$r/lib64${LIBRARY_PATH:+:$LIBRARY_PATH}"; export LD_LIBRARY_PATH="$r/lib:$r/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"; echo "cblas.h found in $c"; break 2; fi; done; done; [ -n "$(echo $CPATH | tr ":" "\n" | while read p; do [ -f "$p/cblas.h" ] && echo y; done)" ] || echo "WARNING: cblas.h not found; FSP mex will fall back to MATLAB"'

for n in $MODELS; do
    # No install() here: compute nodes may lack system C headers (stdio.h), so
    # the Expokit mex must be built ONCE beforehand on the login node, e.g.
    #   module load openblas/0.3.7; export CPATH=<dir with cblas.h>:$CPATH
    #   cd ../SSIT; matlab -batch "install(0,0,0,1,0,1)"
    # The jobs then just use that compiled mex (home directory is shared).
    MCMD="addpath(genpath('src'));addpath(genpath('../SSIT'));rng('shuffle');addpath(genpath('tmpPropensityFunctions'));fitSSAModels(${n});"
    sbatch --job-name=fitSSA${n} --cpus-per-task=${CPUS} \
        --output=logSSA${n}.txt --error=errSSA${n}.txt \
        --wrap="module load ${MATLAB_MODULE} ${BLAS_MODULE}; ${BLAS_SETUP}; srun matlab -batch \"${MCMD}\" < /dev/null"
    sleep 60   # stagger starts: jobs share the model library and parameter files
done
