#!/bin/bash
# uso: dock_one.sh RECEPTOR LIGANDO   (reanudable: salta si ya existe la salida)
REC=$1; LIG=$2
OUT=results/$REC; mkdir -p $OUT
[ -s $OUT/${LIG}_out.pdbqt ] && exit 0
source receptors/${REC}_box.txt
timeout 3000 vina --receptor receptors/${REC}.pdbqt --ligand ligands_ext/${LIG}.pdbqt \
  --center_x $CENTER_X --center_y $CENTER_Y --center_z $CENTER_Z \
  --size_x $SIZE_X --size_y $SIZE_Y --size_z $SIZE_Z \
  --cpu 1 --exhaustiveness 16 --num_modes 9 --seed 42 \
  --out $OUT/${LIG}_out.pdbqt > $OUT/${LIG}_vina.log 2>&1 || rm -f $OUT/${LIG}_out.pdbqt
