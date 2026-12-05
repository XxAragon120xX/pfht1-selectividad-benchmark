import os
ligs = [l.strip() for l in open("ligand_list.txt") if l.strip()]
miss = [(r, l) for r in ["6M2L", "6M20", "7CRZ", "4ZW9"] for l in ligs
        if not (os.path.exists(f"results/{r}/{l}_out.pdbqt") and os.path.getsize(f"results/{r}/{l}_out.pdbqt") > 0)]
print("faltantes:", len(miss))
for r, l in miss:
    log = f"results/{r}/{l}_vina.log"
    tail = open(log, errors="ignore").read().strip().splitlines()[-2:] if os.path.exists(log) else ["(sin log)"]
    print(r, l, "|", " / ".join(tail))
