# Release notes

## v2.0 (revised manuscript)

Code for the revised manuscript. Results differ from v1.2; the reproduction package is version 2 of
the FigShare deposit (doi:10.17044/scilifelab.32593647), whose `MANIFEST.txt` lists the data changes.

Definitions
- One strict list of 1:1 Norway spruce-Scots pine orthologues is used throughout: a pair is a gene of
  each species that occurs in no other row of the OrthoFinder pairwise table and lies in one orthogroup
  of the 27-species analysis. The pairs come from a four-conifer OrthoFinder v2.5.5 run made for this
  study; gene families come from the 27-species orthogroups.
- Category comparisons use only genes and pairs that ComPlEx tested. Placeholder orthogroup values are
  removed before every join; untested genes are excluded, not counted as negatives.
- A dated segmental-duplicate pair consists of two genes on that species' segmental-duplication list.
- Presence-absence variation is scored genome-wide (complete and partial deletions) and replaces the
  198-gene set in the integrative model, Figure S5b and Table S10.

New analyses and outputs
- Joint DE model, DEG-overlap null with expected overlaps, response trajectories of 1:1 orthologue
  pairs, divergence of duplicate copies by age, chance rate of a co-expressolog call by number of tested
  partners, pN/pS against conservation breadth, testable relatives of selection genes, detection of the
  conserved core by matched-point DE.
- Supplementary Table S12 (test statistics of the comparisons reported in the Results) and tables of
  sequencing libraries per condition.

Figures and tables
- Supplementary figures and tables renumbered in order of first citation; Figure 3 adds a schematic of
  the co-expression definitions; Figures 1, 2 and 6 are assembled as vector PDFs.
- Sample sheets: the cold control temperature is 18 C.

`reproduce_paper.sh` runs the new producers as stages.

## v1.2

Code of the submitted manuscript.
