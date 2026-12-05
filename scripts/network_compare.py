#!/usr/bin/env python3
"""Compara redes de varios TAG. Uso: python3 network_compare.py TAG1 TAG2 ...  (lee network_TAG.json en new_md/)
Salida: network_summary.csv (metricas por sistema) y network_jaccard.csv (solapamiento de vecinos del ligando, frecuencia>=50%)"""
import sys, os, json, itertools, csv
base = os.path.expanduser("~/pfht1_screening/new_md")
tags = sys.argv[1:]; R = {t: json.load(open(f"{base}/{t}/network_{t}.json")) for t in tags}
with open("network_summary.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["tag", "aristas", "comunidades", "modularidad", "lig_grado", "lig_betweenness", "n_vecinos50"])
    for t, r in R.items():
        w.writerow([t, r["n_edges"], r["n_comm"], round(r["modularity"], 3), r["lig_degree"], round(r["lig_betweenness"], 4),
                    sum(1 for v in r["lig_neighbors"].values() if v >= 0.5)])
S = {t: {k for k, v in r["lig_neighbors"].items() if v >= 0.5} for t, r in R.items()}
with open("network_jaccard.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["a"] + tags)
    for a in tags:
        w.writerow([a] + [round(len(S[a] & S[b]) / max(1, len(S[a] | S[b])), 2) for b in tags])
print(open("network_summary.csv").read()); print(open("network_jaccard.csv").read())
