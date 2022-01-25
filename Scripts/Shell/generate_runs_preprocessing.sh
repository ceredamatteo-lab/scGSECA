#!/bin/bash
WORKDIR="/scratchnet/cgb_epi/discretizations/preprocessing_0122"

if [ -e "${WORKDIR}" ]; then echo "Folder present"; else mkdir -p "${WORKDIR}"; fi
if [ -e "${WORKDIR}/logs" ]; then echo "Folder logs present"; else mkdir -p "${WORKDIR}/logs"; fi
if [ -e "${WORKDIR}/runs" ]; then echo "Folder runs present"; else mkdir -p "${WORKDIR}/runs"; fi

cd $WORKDIR

for i in $(ls /scratchnet/cgb/SC/cgb_epi/Data/*TPM_protein*);
do
j=$(basename $i);
arrIN=(${j//./ });
echo "${arrIN[0]}";
matrix=${arrIN[0]}
cat <<EOT > "${WORKDIR}/runs/${matrix}.sh"
#PBS -N $matrix
#PBS -o ${WORKDIR}/logs/${matrix}
#PBS -j oe
#PBS -q workq

OUTDIR="${WORKDIR}/${matrix}/"
DIR="/scratchnet/cgb/SC/cgb_epi/Data/"
NCOR=28
BOOT=10


mkdir \$OUTDIR

source /hpcnfs/software/anaconda/anaconda3/etc/profile.d/conda.sh
conda activate /hpcnfs/data/cgb/conda_envs/scGSECA

GMM="/hpcnfs/data/cgb_epi/scGSECA/Scripts/R/preprocessing.R"


Rscript \$GMM ${matrix}.rds \$DIR \$NCOR \$OUTDIR \$BOOT

conda deactivate
EOT
done

#generate run_pipe.sh ---------------------
touch runs/pipe.sh
for i in $(ls /scratchnet/cgb/SC/cgb_epi/Data/*TPM_protein*);
do
j=$(basename $i);
arrIN=(${j//./ });
echo "${arrIN[0]}";
matrix=${arrIN[0]};
printf "qsub -l select=1:ncpus=28:mem=250gb %s\n" "${WORKDIR}/runs/${matrix}.sh" >> runs/pipe.sh;
done;
