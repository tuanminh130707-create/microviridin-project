# microviridin-project

A computational map of the functionally important residues in the microviridin
macrocyclases **MdnB** and **MdnC**, validated against residues already
characterised at the bench.

Bruner Lab, Department of Chemistry, University of Florida.

---

## What this project is

Microviridins are **Group 1 graspetides** — short peptides built by the ribosome
and then cross-linked into protease-inhibiting macrocycles. Two **ATP-grasp
ligases** do the cross-linking: **MdnC** installs the two ester rings, **MdnB**
the amide ring. Both recognise their precursor peptide, **MdnA**, through a
conserved N-terminal *leader peptide* that acts as a recognition handle while
the enzyme modifies the downstream *core peptide*.

Testing every residue of a 324-residue enzyme at the bench is not feasible. The
purpose of this repository is to narrow the field computationally first: rank
each residue by how likely it is to matter functionally, so that mutagenesis can
be aimed rather than exhaustive.

The approach is **evolutionary conservation** — ConSurf / Rate4Site over a
carefully curated set of homologous sequences, mapped onto the crystal
structures — supported by **phylogenetics** (IQ-TREE 2) and **solvent
accessibility** (ChimeraX). MdnB and MdnC are treated separately, since they are
divergent enzyme clades.

## Status

**Complete as of August 2026.** The conservation analysis finished and was
checked against the experimentally known residues. This repository is kept as
the reference record and data source for a follow-on project, which takes the
conserved-residue map as a starting point for ligand-aware machine-learning
redesign of the enzyme. That work lives in its own repository.

## Residue numbering — read this before using any file here

Every file in this repository uses a single numbering scheme, and it is worth
stating explicitly because a one-residue offset silently corrupts every
downstream analysis.

- **Reference sequence:** UniProt **B2G3D0** (`mdnC`, *Microcystis aeruginosa*
  MRC), **324 residues**.
- **Reference structures:** PDB **5IG9** (MdnC bound to the MdnA leader peptide)
  and PDB **5IG8** (MdnB). From Li, Condurso, Li, Ding & Bruner,
  *Nature Chemical Biology* **12**, 973–979 (2016),
  [doi:10.1038/nchembio.2200](https://doi.org/10.1038/nchembio.2200).
- **The mapping is one-to-one:** sequence position *n* corresponds to PDB
  residue `/A:n` in 5IG9 chain A. ConSurf's `POS` column and its `ATOM` column
  agree on this. No offset is required anywhere.
- **Not resolved in the crystal:** residue **1** (the initiator methionine) and
  residues **245–249** (a disordered loop). ConSurf writes `-` in the `ATOM`
  column at these positions; `sasa_chainA.txt` simply omits them.
- **One extra structural residue:** 5IG9 chain A contains a residue numbered
  **325**, which has no counterpart in the 324-residue UniProt sequence. It
  appears in the SASA output and should be dropped when joining to
  sequence-indexed data.
- **The `index` column in `sasa_chainA.txt` is not a residue number.** It is a
  sequential counter that happens to run one behind the residue id. Join on the
  residue id (`/A:n`), never on `index`.

### Caveat: the ConSurf query is not exactly B2G3D0

In both newer ConSurf runs the `SEQ` column (the query sequence submitted to
ConSurf) disagrees with the `ATOM` column (the residue actually present in
5IG9) at positions **10, 59, 69, 133 and 270**, where the structure matches
B2G3D0 and the query does not. The query used for the homolog search was
therefore a closely related MdnC, not B2G3D0 itself.

The positions are few and none of them is a validation residue, so the two are
comparable across the remaining ~319 positions. But **any analysis that joins
these conservation grades to a B2G3D0-indexed dataset must first assert
position-by-position that the wild-type residues agree, and exclude the
positions where they do not.** Do not assume the join is safe.

## Repository layout

```
data/        input sequences, alignments, HMM profiles, BLAST output,
             IQ-TREE run files, the two PDB structures
notebooks/   the analysis pipeline, roughly in the order it was built
notebooks/archive/   an earlier version of the ConSurf curation pipeline
results/     ConSurf runs and structural measurements (see below)
figures/     rendered figures
papers/      methods documentation and the literature review
```

## The three ConSurf runs

Conservation was computed three times over different homolog sets. They are kept
separately rather than merged, because the choice of homolog set is the main
methodological judgement in the whole project and the runs are the evidence for
it.

| Run | Folder | Sequences in MSA | Notes |
|---|---|---|---|
| Original | `results/1786332845_ConSurf/` | — | First pass; full ConSurf download including ChimeraX and PyMOL sessions |
| Focused | `results/consurf_focused/` | 71 | Narrow, all-cyanobacterial homolog set |
| Spike | `results/consurf_spike/` | 97 | Broader set |

Grades run 1–9, where **9 is the most conserved** and 1 the most variable.
ConSurf also reports, per position, whether the residue is buried or exposed
(`B/E`) and whether it classifies as *functional* (highly conserved and exposed)
or *structural* (highly conserved and buried) in the `F/S` column.

## Validation against known residues

The analysis was checked against residues characterised independently:

- **ATP-binding cluster** — K125, K166, Q207, E215, D281, E294, N296
- **α7 leader-recognition residues** — E191, D192, N195
- the conserved **DxR-motif** arginine
- the lab's own fused-MdnBC mutant series (H573E, H193E, His→Ala)

Result, consistent across both the focused and spike runs: **all seven
ATP-binding residues score grade 9**, the maximum. The analysis recovers the
known cofactor site without being told about it.

The α7 leader-recognition residues behave differently. **D192 is strongly
conserved** (grade 9 focused, grade 8 spike, classified *functional* in both),
but **E191 (grade 4) and N195 (grade 5) are not** — both runs agree they are
variable positions, though their residue-variety columns show the chemistry is
partly preserved (E191 is E 49–56% / D 26–35%; N195 is N 52–71% / H 17–22%).
Conservation alone therefore does not explain why E191 and N195 matter
experimentally, which is an open question rather than a settled one.

## Toolchain

| Step | Tool |
|---|---|
| Homolog search | BLAST; HMMER / `hmmscan` with TIGR04184 (IPR026439, ester-forming) and TIGR04185 (IPR026446, amide-forming) |
| Gene-cluster dataset | RODEO graspetide dataset (`data/Ramesh_Rodeo_data.xlsx`) |
| Dereplication | CD-HIT at 0.90 identity |
| Alignment | MAFFT L-INS-i |
| Alignment trimming | trimAl |
| Phylogenetics | IQ-TREE 2 with ModelFinder — best model **LG+I+R5** by BIC, on 79 sequences (71 cyanobacterial in-group + 8 non-cyanobacterial outgroup) and 334 trimmed columns |
| Conservation | ConSurf / Rate4Site |
| Structure, solvent accessibility | ChimeraX (`measure sasa`) |
| Tree preview | FastTree |

## Known gaps

Four files from the August 2026 work are not yet committed. They live in the
project's Claude knowledge base and should be added verbatim from there rather
than retyped — these are numeric data files and transcription is not worth the
risk:

- `results/consurf_focused/focused_5IG9_consurf_grades.txt`
- `results/consurf_focused/focused_msa_fasta.txt`
- `results/consurf_spike/spike_run_5IG9_consurf_grades.txt`
- `results/consurf_spike/spike_msa_fasta.aln.txt`

Also missing: `data/spike_run/leader binding residues.pdb`, which survived only
on the original laptop, and the notebook that produced the August 22 outputs
(`MdnC_binding_surface_and_E191.ipynb`), which was lost. Its inputs and outputs
both survive; only the code between them is gone.
