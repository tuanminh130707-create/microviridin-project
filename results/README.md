# results/

Conservation and structural measurements. See the root `README.md` for the
numbering convention — it matters here more than anywhere else in the repository.

## Folders

- **`1786332845_ConSurf/`** — the first ConSurf run, as downloaded. Contains the
  grades file, the conservation-scored PDB, the tree, the alignment, the
  per-position residue-variety table, and ready-to-open ChimeraX and PyMOL
  sessions. The `.tar.gz` archive of this folder was removed from the repository
  in December 2026: every one of its 16 entries was already extracted here, so
  it was pure duplication.

- **`consurf_focused/`** — second run, narrow all-cyanobacterial homolog set,
  71 sequences in the alignment.

- **`consurf_spike/`** — third run, broader homolog set, 97 sequences.

- **`structure/`** — measurements taken from 5IG9 chain A in ChimeraX.
  - `sasa_chainA.txt` — solvent-accessible surface area per residue, chain A
    alone with the leader peptide absent. Total 18,530 Å² over 2,559 atoms.
    Values below 1e-6 are written as `0.000`. Residues 245–249 are absent.
  - `MdnC_contact_residues_consensus.csv` — the 19-residue consensus contact set
    derived from the eight crystallographic copies of MdnC in 5IG9.

## Reading a ConSurf grades file

Columns, in order: `POS` (sequence position), `SEQ` (query residue), `ATOM`
(the residue in the PDB, three-letter, with its chain and number), `SCORE`
(normalised conservation — **more negative means more conserved**), `COLOR`
(grade 1–9, **9 = most conserved**), the Bayesian confidence interval, `B/E`
(buried or exposed), `F/S` (functional = conserved and exposed; structural =
conserved and buried), `MSA DATA` (non-gapped sequences at that position out of
the total), and `RESIDUE VARIETY` (the observed amino acids with frequencies).

Two things to watch. `SCORE` and `COLOR` run in opposite directions, so check
which one a script is using. And the grade boundaries are **recalculated per
run** — they are printed in each file's header — so a grade 9 in one run is not
numerically the same cut-off as a grade 9 in another. Compare `SCORE` values, or
ranks, when comparing across runs.
