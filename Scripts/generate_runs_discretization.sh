#!/bin/bash
WORKDIR="/scratchnet/cgb_epi/discretizations"

if [ -e "${WORKDIR}" ]; then echo "Folder present"; else mkdir -p "${WORKDIR}"; fi
if [ -e "${WORKDIR}/logs" ]; then echo "Folder logs present"; else mkdir -p "${WORKDIR}/logs"; fi
if [ -e "${WORKDIR}/runs" ]; then echo "Folder runs present"; else mkdir -p "${WORKDIR}/runs"; fi

cd $WORKDIR

cat <<EOT > "${WORKDIR}/runs/discretize.sh"
#PBS -N discretizeData
#PBS -o ${WORKDIR}/logs/discretize
#PBS -j oe
#PBS -q workq

DATADIR="/scratchnet/cgb_epi/Data"
SUGGESTION="/scratchnet/cgb/SC/cgb_epi/preprocessing_0122"
OUTDIR="/scratchnet/cgb_epi/discretizations"

NCPU=28
WORKDIR="/hpcnfs/data/cgb_epi/scGSECA"

source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh
conda activate /hpcnfs/data/cgb/conda_envs/scGSECA

discretize="/scratchnet/cgb_epi/Scripts/run_discretization.R"


Rscript \$discretize \$DATADIR \$SUGGESTION \$OUTDIR \$NCPU

conda deactivate
EOT

#generate run_pipe.sh ---------------------
touch runs/pipe.sh
printf "qsub -l select=1:ncpus=28:mem=250gb %s\n" "${WORKDIR}/runs/discretize.sh" >> runs/pipe.sh;
