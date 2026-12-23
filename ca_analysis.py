"""Comparative sequence analysis of carbonic anhydrases (CAs) from organisms
relevant to biological carbon capture.

Pipeline: NCBI Protein search -> FASTA -> physicochemical properties ->
pairwise global alignment (BLOSUM62) -> identity matrix -> neighbour-joining tree.

Usage:
    python ca_analysis.py --email you@example.com        # real run (needs internet)
    python ca_analysis.py --demo                          # synthetic data, tests the code only
"""
import argparse, random, time
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from Bio import Entrez, SeqIO, Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

# Edit this list to change the organisms. The first is the CA studied for CO2 capture.
ORGANISMS = [
    "Sporosarcina pasteurii",
    "Escherichia coli",
    "Synechocystis sp. PCC 6803",
    "Chlamydomonas reinhardtii",
    "Arabidopsis thaliana",
    "Homo sapiens",
]

def fetch_sequences(email, outdir):
    """Take the top RefSeq hit per organism. CHECK selection_log.csv afterwards:
    an organism can have several CA classes (alpha, beta, gamma) and the top hit
    is not guaranteed to be the one you want."""
    Entrez.email = email
    records, log = [], []
    for org in ORGANISMS:
        term = f'carbonic anhydrase[Title] AND "{org}"[Organism] AND srcdb_refseq[PROP]'
        ids = Entrez.read(Entrez.esearch(db="protein", term=term, retmax=1))["IdList"]
        time.sleep(0.4)
        if not ids:
            print(f"No hit for {org}"); continue
        rec = SeqIO.read(Entrez.efetch(db="protein", id=ids[0], rettype="fasta", retmode="text"), "fasta")
        time.sleep(0.4)
        rec.id = f"{org.split()[0][0]}.{org.split()[1]}_{rec.id}"
        records.append(rec)
        log.append({"organism": org, "accession": rec.id, "description": rec.description, "length": len(rec.seq)})
    pd.DataFrame(log).to_csv(outdir / "selection_log.csv", index=False)
    return records

def demo_sequences():
    """Synthetic, randomly mutated sequences. For testing the code only; NOT real biology."""
    random.seed(1); aa = "ACDEFGHIKLMNPQRSTVWY"
    base = [random.choice(aa) for _ in range(240)]
    recs = []
    for i, rate in enumerate([0.1, 0.25, 0.4, 0.5, 0.6, 0.7]):
        s = [random.choice(aa) if random.random() < rate else c for c in base]
        recs.append(SeqRecord(Seq("".join(s)), id=f"DEMO_{i+1}", description="synthetic"))
    return recs

def properties(records):
    rows = []
    for r in records:
        pa = ProteinAnalysis(str(r.seq).replace("X", "").replace("*", ""))
        rows.append({"id": r.id, "length": len(r.seq), "mol_weight_Da": round(pa.molecular_weight(), 1),
                     "pI": round(pa.isoelectric_point(), 2), "instability_index": round(pa.instability_index(), 2),
                     "GRAVY": round(pa.gravy(), 3)})
    return pd.DataFrame(rows).set_index("id")

def identity_matrix(records):
    al = PairwiseAligner()
    al.mode = "global"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = -10, -0.5
    ids = [r.id for r in records]
    seqs = [str(r.seq).replace("*", "") for r in records]
    m = pd.DataFrame(1.0, index=ids, columns=ids)
    for i in range(len(seqs)):
        for j in range(i):
            aln = al.align(seqs[i], seqs[j])[0]
            matches = sum(a == b for (s1, e1), (s2, e2) in zip(aln.aligned[0], aln.aligned[1])
                          for a, b in zip(seqs[i][s1:e1], seqs[j][s2:e2]))
            m.iloc[i, j] = m.iloc[j, i] = matches / max(len(seqs[i]), len(seqs[j]))
    return m

def make_tree(ident):
    names = list(ident.index)
    dist = (1 - ident).values
    lower = [[float(dist[i][j]) for j in range(i + 1)] for i in range(len(names))]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, lower))
    for c in tree.get_nonterminals():
        c.name = None
    return tree

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--email"); ap.add_argument("--demo", action="store_true")
    a = ap.parse_args()
    if not a.demo and not a.email:
        ap.error("provide --email (NCBI requires it) or use --demo")
    out = Path("results_demo" if a.demo else "results"); out.mkdir(exist_ok=True)
    records = demo_sequences() if a.demo else fetch_sequences(a.email, out)
    if len(records) < 3:
        raise SystemExit("Need at least 3 sequences.")
    SeqIO.write(records, out / "sequences.fasta", "fasta")

    props = properties(records); props.to_csv(out / "properties.csv")
    ident = identity_matrix(records); ident.round(3).to_csv(out / "identity_matrix.csv")

    fig, ax = plt.subplots(figsize=(7, 6))
    im = ax.imshow(ident.values, cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(len(ident))); ax.set_xticklabels(ident.index, rotation=60, ha="right", fontsize=8)
    ax.set_yticks(range(len(ident))); ax.set_yticklabels(ident.index, fontsize=8)
    fig.colorbar(im, label="Sequence identity"); ax.set_title("Pairwise identity (global alignment, BLOSUM62)")
    fig.tight_layout(); fig.savefig(out / "identity_heatmap.png", dpi=200); plt.close(fig)

    tree = make_tree(ident)
    fig, ax = plt.subplots(figsize=(7, 5))
    Phylo.draw(tree, axes=ax, do_show=False); ax.set_title("Neighbour-joining tree (1 - identity)")
    fig.tight_layout(); fig.savefig(out / "nj_tree.png", dpi=200); plt.close(fig)

    lo = ident.where(~(ident == 1.0)).stack()
    print(props.to_string()); print("\nIdentity range:", round(lo.min(), 3), "-", round(lo.max(), 3))
    print("Outputs written to", out)

if __name__ == "__main__":
    main()
