#!/usr/bin/env Rscript
## table_s9_duplicate_divergence.R - Supplementary Table S9 (Reviewer 1 comment 1): expression divergence of
## segmental-duplicate copies within species, by age of the duplication.
## Input: results/integration/ap110/ (src/ComPlEx/ap110_duplicate_divergence.R, ap110_shared_reads_summary.R):
## ap110_pair_measures.tsv, ap110_tests.tsv, ap110_partition_vs_independence.tsv, ap110_shared_reads_by_ks.tsv,
## ap110_shared_reads_sensitivity.tsv.
## Output: manuscript/supplementary/Supplementary_Table_S9_duplicate_divergence.xlsx
suppressPackageStartupMessages({ library(data.table); library(writexl) })
outfile <- "manuscript/supplementary/Supplementary_Table_S9_duplicate_divergence.xlsx"
I <- "results/integration/ap110"
CLS <- c(shared_SD = "shared", lineage_SD = "lineage-specific")
pm <- fread(file.path(I, "ap110_pair_measures.tsv"))
stopifnot(all(pm$sd_class %in% names(CLS)))
pairs <- pm[, .(Dataset = dataset, Species = species, Orthogroup = hog, `Duplicate class` = CLS[sd_class], Gene1 = gene1,
                Gene2 = gene2, Ks = signif(Ks, 4), `Ks used for age` = ks_usable, `Copy correlation (r)` = round(coexpr, 4),
                `DE copies` = n_de, `Organ-bias difference` = round(organ_diff, 4))]
tests <- fread(file.path(I, "ap110_tests.tsv"))
part <- fread(file.path(I, "ap110_partition_vs_independence.tsv"))[, sd_class := CLS[sd_class]]
reads <- fread(file.path(I, "ap110_shared_reads_by_ks.tsv"))
sens <- fread(file.path(I, "ap110_shared_reads_sensitivity.tsv"))
legend <- data.frame(Sheet_column = c(
  "Pairs: Dataset", "Pairs: Orthogroup", "Pairs: Duplicate class", "Pairs: Ks / Ks used for age",
  "Pairs: Copy correlation (r)", "Pairs: DE copies", "Pairs: Organ-bias difference",
  "Age tests", "Independence", "Shared reads by Ks", "Shared reads sensitivity"),
  Definition = c(
  "SCN/SCR/SDN/SDR = Norway spruce cold/drought needle/root; PCN/PCR/PDN/PDR = Scots pine; *_organ = species x stress (organ-bias rows).",
  "N10 hierarchical orthogroup of the two copies (both segmental-duplicate block genes of the same species).",
  "shared = the family also has segmental-duplicate genes in the other species; lineage-specific = only in this species (family-level label).",
  "Synonymous divergence (Nei-Gojobori with Jukes-Cantor correction); missing or > 2 left out of age analyses only.",
  "Pearson r of the two copies across all samples of the data set; both copies expressed (maximum condition-mean normalised count >= 5).",
  "Number of the two copies that are differentially expressed in the data set (0, 1, 2).",
  "Absolute difference between the copies in mean needle minus mean root expression (VST), pairs expressed in both organs.",
  "Per measure and data set: family-level Spearman rho with Ks and BH-adjusted P; pair-level rho with family-bootstrap interval; shared vs lineage-specific family medians, Mann-Whitney P and Ks-adjusted difference (lm) with BH-adjusted P.",
  "Among pairs with >= 1 DE copy: observed share with only one DE copy vs 2p(1 - p) / (1 - (1 - p)^2), p = DE share of the data set's expressed pair genes.",
  "Per Salmon run and Ks bin: reads in equivalence classes shared with the other copy / the copy's reads (larger of the two copies; pairs with >= 100 reads on both).",
  "Family-level Spearman rho with Ks for all pairs and for pairs with a shared-read fraction <= 0.10."),
  check.names = FALSE)
caption <- paste0("Supplementary Table S9. Expression divergence of segmental-duplicate copies. For each within-species pair of ",
  "segmental-duplicate genes in the same hierarchical orthogroup: species, orthogroup, duplicate class (shared or ",
  "lineage-specific), Ks, and per dataset the correlation of the two copies, the number of differentially expressed copies and ",
  "the difference in organ bias. Further sheets give the age tests per dataset and measure, the comparison with the expectation ",
  "for independent responses, and the fraction of reads shared between copies by age.")
write_xlsx(list(`Supplementary Table S9` = pairs, `Age tests` = tests, Independence = part, `Shared reads by Ks` = reads,
                `Shared reads sensitivity` = sens, Legend = legend, Caption = data.frame(Caption = caption, check.names = FALSE)),
           outfile)
invisible(system2("python3", c("manuscript/supplementary/strip_xlsx_drawings.py", outfile)))  # submission-clean xlsx
cat("Wrote", outfile, ":", nrow(pairs), "pair rows\n")
