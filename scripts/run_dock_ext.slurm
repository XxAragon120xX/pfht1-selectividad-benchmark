#!/bin/bash
#SBATCH --job-name=dockext
#SBATCH --partition=multi
#SBATCH --time=12:00:00
#SBATCH --gres=gpu:1
#SBATCH --nodes=1
#SBATCH --cpus-per-task=10
# Docking Vina de ligand_list.txt en 4 receptores, 10 procesos en paralelo (1 CPU c/u). Reanudable: reenvia el mismo script.
source ~/miniconda3/etc/profile.d/conda.sh
conda activate docking_env
cd $SLURM_SUBMIT_DIR
chmod +x dock_one.sh
for REC in 6M2L 6M20 7CRZ 4ZW9; do
  while read LIG; do echo "$REC $LIG"; done < ligand_list.txt
done > jobs_ext.txt
echo "$(wc -l < jobs_ext.txt) docking en total"
cat jobs_ext.txt | xargs -P 10 -L 1 ./dock_one.sh
echo "FIN: $(ls results/*/*_out.pdbqt | wc -l) salidas"
