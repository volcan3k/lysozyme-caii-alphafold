# AI-based structure prediction and functional analysis of human lysozyme C and carbonic anhydrase II

Scripts and data behind the dissertation *"AI Based: Structure Prediction and Functional Analysis of Lysozyme C and Carbonic Anhydrase II"*
(Nishan Shoni, B.Sc. Bioinformatics, Kathmandu University; work done at the School of Biotechnology, FS University, 6 October – 30 November 2026; supervisor Dr. Rehan Sultan Khan).

The project predicts the structures of human lysozyme C (UniProt P61626, mature chain residues 19–148) and human carbonic anhydrase II (UniProt P00918, with one Zn²⁺) with AlphaFold 3, and checks the models with sequence analysis, validation servers, comparison with crystal structures (PDB 1LZ1 and 3KS3), pocket prediction and structural neighbour searches.
The comparison with 1LZ1 and 3KS3 is **not a blind test**: both structures were released before AlphaFold's training cutoff.

## How the work was done

Most steps were run by hand on public web servers (all used in November 2026). The Python scripts in this repository cover the parts that were calculated locally.

| Step | Tool | Where in this repository |
|---|---|---|
| Sequences | UniProt (https://www.uniprot.org) | `data/sequences/` |
| Sequence properties | ExPASy ProtParam (https://web.expasy.org/protparam/) | `scripts/props.py` recalculates the values → `data/props.json` |
| Homologue search | NCBI BLASTp, Swiss-Prot (https://blast.ncbi.nlm.nih.gov) | `data/blast_interpro/*_blastp.csv` |
| Families and domains | InterPro (https://www.ebi.ac.uk/interpro/) | `data/blast_interpro/` |
| Secondary structure prediction | PSIPRED 4.0 (http://bioinf.cs.ucl.ac.uk/psipred/) | `data/psipred/` |
| 3D prediction | AlphaFold Server, AlphaFold 3 (https://alphafoldserver.com) | `data/alphafold_lysozyme/`, `data/alphafold_ca2_zn/` |
| Stereochemistry | MolProbity (http://molprobity.biochem.duke.edu) | `data/molprobity/` (input PDB files and per-residue tables) |
| Model quality | SAVES v6.0 (ERRAT, Verify3D), SWISS-MODEL QMEANDisCo | results are in Table 13 of the report only |
| Secondary structure of the models | UCSF ChimeraX `dssp` command (https://www.cgl.ucsf.edu/chimerax/) | `data/chimerax_dssp/` |
| Comparison with crystal structures | TM-align (https://zhanggroup.org/TM-align/) | results are in Table 20 and Figures 7–8 of the report only |
| Pockets | CASTpFold (https://cfold.bme.uic.edu/castpfold/), PrankWeb / P2Rank 2.5.1 (https://prankweb.cz) | `data/prankweb/` (CASTpFold results are in Table 17 of the report only) |
| Structural neighbours | DALI (http://ekhidna2.biocenter.helsinki.fi/dali/) | `data/dali/` |

## Scripts

Run them from anywhere with Python 3 (`pip install numpy matplotlib`). Each script changes into `data/`, reads its inputs there and writes its outputs next to them.

| Script | What it does |
|---|---|
| `scripts/props.py` | Molecular weight, pI, GRAVY, aliphatic index, extinction coefficients and composition of the sequences |
| `scripts/sequence_analysis.py` | Global alignment of human and hen lysozyme (BLOSUM62), check of the catalytic residues and cysteines, Kyte–Doolittle hydropathy, writes the FASTA files |
| `scripts/parse_alphafold.py` | Reads the AlphaFold output: pLDDT, PAE, confidence summaries, model geometry (Zn–N and S–S distances, Ramachandran regions), comparison of models 1–4 with model 0 → `data/af_results.json` |
| `scripts/template_rmsd.py` | Cα RMSD of model 0 against the PDB templates AlphaFold used → `data/af_extra.json` |
| `scripts/secondary_structure_compare.py` | Compares the ChimeraX DSSP assignment with PSIPRED (Tables 9 and 10 of the report) |
| `scripts/make_figures.py` | Redraws Figures 1–4 of the report (styling may differ slightly from the printed figures) |

Suggested order: `props.py` → `sequence_analysis.py` → `parse_alphafold.py` → `template_rmsd.py` → `secondary_structure_compare.py` → `make_figures.py`.
The scripts were re-run on a clean copy of this repository and reproduce `data/props.json` and `data/af_results.json` exactly.

## What is not included

- Raw outputs of ERRAT, Verify3D, QMEANDisCo, TM-align and CASTpFold (the numbers are in the report).
- ChimeraX session files and the screenshots used for Figures 5–8.
- The multiple sequence alignments that AlphaFold Server returned (large; not used by the scripts).
- The lysozyme DSSP file keeps the ChimeraX helix and ladder summaries as printed, but its residue lines were reduced to the label only (see the header of the file).

## Licence and terms

- The scripts are released under the MIT licence (`LICENSE`).
- The AlphaFold 3 outputs in `data/alphafold_*` are subject to the **AlphaFold Server Output Terms of Use** (`terms_of_use.md` in each folder, https://alphafoldserver.com/output-terms): non-commercial use only, with these terms kept alongside the files.
- Other data come from the servers listed above and remain subject to their own terms.

## References for the main tools

Abramson J et al. (2024) Accurate structure prediction of biomolecular interactions with AlphaFold 3. *Nature* 630, 493–500.
Kabsch W, Sander C (1983) *Biopolymers* 22, 2577–2637 (DSSP). Křivák R, Hoksza D (2018) *J Cheminform* 10, 39 (P2Rank). Holm L (2022) *Nucleic Acids Res* 50, W210 (DALI). Zhang Y, Skolnick J (2005) *Nucleic Acids Res* 33, 2302 (TM-align). Williams CJ et al. (2018) *Protein Sci* 27, 293 (MolProbity).
