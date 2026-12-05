#!/usr/bin/env python3
"""Red de interaccion residuo-residuo (proteina + ligando) de una trayectoria seca.
Uso: python3 network_md.py TAG [inicio_frame=200] [paso=5] [base=~/pfht1_screening/new_md]
Lee  <base>/TAG/{protlig_dry.gro,protlig_dry.xtc,ligname.txt}; escribe <base>/TAG/network_TAG.json y network_TAG_nodes.csv
Contacto residuo-residuo: distancia minima entre atomos pesados < 4.5 A, |i-j|>=3 en secuencia. Frecuencia = fraccion de frames.
Grafo persistente: aristas con frecuencia >= 0.5 (peso = 0.05-log(freq), para evitar pesos cero). Metricas: grado, intermediacion (betweenness), comunidad
(modularidad voraz). Numeracion cristalografica: si hay 447 residuos de proteina se mapea al esquema 24-61,70-184,200-493."""
import sys, os, json, math
import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import capped_distance
import networkx as nx
from networkx.algorithms.community import greedy_modularity_communities

tag = sys.argv[1]
start = int(sys.argv[2]) if len(sys.argv) > 2 else 200
step = int(sys.argv[3]) if len(sys.argv) > 3 else 5
base = os.path.expanduser(sys.argv[4]) if len(sys.argv) > 4 else os.path.expanduser("~/pfht1_screening/new_md")
d = f"{base}/{tag}"
lig = open(f"{d}/ligname.txt").read().split()[0]
u = mda.Universe(f"{d}/protlig_dry.gro", f"{d}/protlig_dry.xtc")
prot = u.select_atoms("protein and not name H*")
ligat = u.select_atoms(f"resname {lig} and not name H*")
assert len(ligat) > 0, f"ligando '{lig}' no encontrado"
res = list(prot.residues)
crys = list(range(24, 62)) + list(range(70, 185)) + list(range(200, 494))
if len(res) == len(crys):
    num = crys; mapped = True
else:
    num = [int(r.resid) for r in res]; mapped = False
names = [r.resname for r in res]
print(f"{tag}: {len(res)} residuos proteina, ligando {lig} ({len(ligat)} atomos pesados), numeracion cristal: {mapped}")
if mapped:
    chk = {n: nm for n, nm in zip(num, names)}
    print("  chequeo: res44=", chk[44], "res51=", chk[51], "res447=", chk[447], "(esperado VAL, LYS, ASP)")
n = len(res); L = n  # indice del ligando
atom_res = np.empty(len(prot), int)
for i, r in enumerate(res): atom_res[np.isin(prot.indices, r.atoms.indices)] = i
allat = prot + ligat
idx_res = np.concatenate([atom_res, np.full(len(ligat), L)])
cnt = np.zeros((n + 1, n + 1)); nfr = 0
for ts in u.trajectory[start::step]:
    pairs = capped_distance(allat.positions, allat.positions, 4.5, box=ts.dimensions, return_distances=False)
    ri, rj = idx_res[pairs[:, 0]], idx_res[pairs[:, 1]]
    m = ri < rj
    s = set(zip(ri[m].tolist(), rj[m].tolist()))
    for a, b in s:
        if b != L and (b - a) < 3: continue
        cnt[a, b] += 1; cnt[b, a] += 1
    nfr += 1
freq = cnt / nfr
G = nx.Graph()
for i in range(n + 1): G.add_node(i)
for i in range(n + 1):
    for j in range(i + 1, n + 1):
        if freq[i, j] >= 0.5: G.add_edge(i, j, weight=0.05 - math.log(freq[i, j]), freq=freq[i, j])
G.remove_nodes_from([k for k in list(G.nodes) if G.degree(k) == 0 and k != L])
btw = nx.betweenness_centrality(G, weight="weight")
comms = list(greedy_modularity_communities(G, weight="freq"))
com = {k: ci for ci, c in enumerate(comms) for k in c}
label = lambda k: f"{num[k]}{names[k]}" if k < n else lig
rows = [(label(k), (num[k] if k < n else -1), G.degree(k) if k in G else 0, btw.get(k, 0), com.get(k, -1)) for k in range(n + 1)]
import csv
with open(f"{d}/network_{tag}_nodes.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["residuo", "num", "grado", "betweenness", "comunidad"]); w.writerows(rows)
lig_nb = {label(j): float(freq[L, j]) for j in range(n) if freq[L, j] >= 0.2}
top_b = sorted(((label(k), btw[k]) for k in btw), key=lambda x: -x[1])[:10]
lig_comm = com.get(L, -1); lig_comm_size = len(comms[lig_comm]) if lig_comm >= 0 else 0
out = dict(tag=tag, frames=nfr, ligand=lig, mapped=mapped, n_edges=G.number_of_edges(), n_comm=len(comms),
           modularity=nx.algorithms.community.modularity(G, comms, weight="freq"),
           lig_betweenness=btw.get(L, 0.0), lig_degree=G.degree(L) if L in G else 0,
           lig_comm_size=lig_comm_size, lig_neighbors=lig_nb, top_betweenness=top_b)
json.dump(out, open(f"{d}/network_{tag}.json", "w"), indent=1)
print(f"  frames={nfr} aristas={out['n_edges']} comunidades={out['n_comm']} Q={out['modularity']:.3f}")
print(f"  ligando: grado={out['lig_degree']} betweenness={out['lig_betweenness']:.4f} vecinos(>=20%)={len(lig_nb)}")
print("  top betweenness:", ", ".join(f"{a}:{b:.3f}" for a, b in top_b[:5]))
