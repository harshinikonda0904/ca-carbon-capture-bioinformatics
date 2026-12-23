# Comparative sequence analysis of carbonic anhydrases for biological carbon capture

Carbonic anhydrases (CAs) speed up the conversion of CO2 to bicarbonate. Some bacterial CAs
are studied for CO2 capture. This project compares CA protein sequences from microbes, an alga,
a plant and humans using NCBI data and a short Python pipeline.

## Questions
1. How similar are CA sequences from carbon-capture-relevant microbes to those of other organisms?
2. Do the sequences group in a way that matches their evolutionary relationships?
3. How do their basic properties (mass, pI, stability, hydrophobicity) compare?

## Method
1. Fetch the top RefSeq CA protein per organism from NCBI Protein (Biopython Entrez).
2. Compute molecular weight, pI, instability index and GRAVY (Bio.SeqUtils.ProtParam).
3. Run global pairwise alignment (BLOSUM62, gap open -10, extend -0.5) and calculate identity.
4. Build a neighbour-joining tree from 1 - identity and plot a heatmap and tree.

## Run
```
pip install -r requirements.txt
python ca_analysis.py --email your_email@example.com
```
Outputs go to `results/`: `sequences.fasta`, `selection_log.csv`, `properties.csv`,
`identity_matrix.csv`, `identity_heatmap.png`, `nj_tree.png`.
`python ca_analysis.py --demo` runs the code on synthetic sequences to test it.

## Results
_Fill this in after your real run, using your own numbers._
- Identity range across sequences: ...
- Most similar pair: ...
- Tree observations: ...
- Property observations: ...

## Limitations
- The top search hit may be a different CA class (alpha, beta or gamma), so check `selection_log.csv`.
- Pairwise-identity trees are approximate. A multiple sequence alignment with maximum-likelihood
  tools (MAFFT, IQ-TREE) would be more rigorous.
- One sequence per organism, with no experimental validation.

## Possible extensions
BLAST against RefSeq, conserved-domain search, active-site residue comparison, structure
comparison with AlphaFold models.
