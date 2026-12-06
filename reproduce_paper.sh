#!/usr/bin/env bash
###############################################################################
# reproduce_paper.sh — single driver that regenerates every figure, table and
# reported number in van Zalen et al. from the committed scripts + the deposited
# data (FigShare + ENA genomes).
#
# HOW TO REPRODUCE (see README.md + SOURCES.tsv for the file list and DOIs):
#   1. Clone this repository (the scripts).
#   2. Download the FigShare deposits listed in SOURCES.tsv and extract them in
#      place, so the repo contains data/expression, data/dds, data/annotation,
#      data/popgen … , data/annotation/gene_annotation.tsv.gz and results/ComPlEx/ (the deposited
#      ComPlEx co-expression network output).
#   3. Place the genome CDS/protein/repeat files under $DATA_ROOT (default
#      ./genome_data) as sprucev2/ and pinev1/ (ENA assemblies; see SOURCES.tsv).
#   4. Run:  DATA_ROOT=/path/to/genome_data ./reproduce_paper.sh
#
# ENVIRONMENT:
#   DATA_ROOT  genome CDS/AA/repeat/TSS dir (default ./genome_data)
#   R          Rscript                       (default: Rscript)
#   PY_SCI     python with scipy+pandas       (default: python3)
#   PY_BIO     python with Biopython+scipy    (default: python3; cross-species Ka/Ks)
#
# Stages run in dependency order; each is logged to reproduce_paper.log.
# STOP_ON_FAIL=1 aborts on the first failure (default: continue, report at end).
###############################################################################
set -uo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; cd "$HERE"
export SPRUCE_PINE_DEPOSIT="$HERE"
export DATA_ROOT="${DATA_ROOT:-$HERE/genome_data}"
R="${R:-Rscript}"; PY_SCI="${PY_SCI:-python3}"; PY_BIO="${PY_BIO:-python3}"
export PYTHONUNBUFFERED=1
STOP_ON_FAIL="${STOP_ON_FAIL:-0}"
LOG="$HERE/reproduce_paper.log"; : > "$LOG"
ok=0; fail=0; failed_stages=""

# START_AT=<stage-name>: skip every stage before the named one (they still print as SKIP). For
# re-running only a downstream segment after an upstream change, when the upstream outputs are known
# current. With no START_AT the whole pipeline runs. Does NOT relax the no-cache rule for stages that
# do run — each still executes its producer.
START_AT="${START_AT:-}"; _reached=1; [ -n "$START_AT" ] && _reached=0
stage(){ local name="$1"; shift; local t0=$SECONDS
  if [ "$_reached" = 0 ]; then
    if [ "$name" = "$START_AT" ]; then _reached=1; else
      printf '%s%-34s SKIP (before START_AT=%s)\n' '-- ' "$name" "$START_AT"; return 0; fi
  fi
  printf '[%s] %s%-34s ' "$(date '+%Y-%m-%d %H:%M:%S')" '-- ' "$name"
  if "$@" >>"$LOG" 2>&1; then printf 'OK   (%ds)\n' $((SECONDS-t0)); ok=$((ok+1))
  else printf 'FAIL (%ds)  see reproduce_paper.log\n' $((SECONDS-t0))
    fail=$((fail+1)); failed_stages="$failed_stages $name"
    [ "$STOP_ON_FAIL" = 1 ] && { echo "STOP_ON_FAIL set — aborting."; exit 1; }
  fi; }
# NOTE: every stage runs its producer on every invocation — there is no output-cache skip. The
# genome-input producers (Ka/Ks, dN/dS, promoter FASTA/TE, FIMO) therefore REQUIRE the genome files
# under DATA_ROOT and a FIMO binary; without them those stages fail loudly (as they should) rather than
# being silently skipped. The deposited copies of their outputs are a cross-check target, not a trusted
# input.
rmd(){ "$R" -e "rmarkdown::render('$1', quiet=TRUE)"; }

# Output directory skeleton — created up front so a from-empty run does not fail on a missing
# target dir (e.g. the DE renders save() into data/DEG_lists). Producers that dir.create their
# own subdir still work; this just guarantees the common output roots exist.
mkdir -p data/DEG_lists \
         results/ComPlEx/RData \
         results/integration/centrality results/integration/chs3 \
         results/integration/fig4 results/integration/figures results/integration/go \
         results/final_figures

echo "=== reproduce_paper.sh  (DATA_ROOT=$DATA_ROOT) ==="

# ── DIFFERENTIAL EXPRESSION — per condition DE tables (feed Fig 1c, Fig 2, S3) ──
for f in SpruceColdNeedle SpruceColdRoot SpruceDroughtNeedle SpruceDroughtRoot \
         PineColdNeedle PineColdRoot PineDroughtNeedle PineDroughtRoot; do
  stage "DE_$f"                        rmd "src/BioQA_DE/DE_$f.Rmd"
done
stage "build_deg_overlap_counts"       "$R"      src/BioQA_DE/build_deg_overlap_counts.R
stage "libraries_per_condition"        "$R"      src/BioQA_DE/libraries_per_condition.R      # libraries per condition (Supplementary Methods)
stage "ComPlExDataPrep"                "$R"      src/ComPlEx/ComPlExDataPrep.R   # per-condition VST (Fig 1 PCA + ComPlEx inputs)

# ── CO-EXPRESSION NETWORKS — rebuilt from the VST matrices every run (NOT a deposited input). ─
# The four ComPlEx co-expressolog networks are a core analysis stage and are regenerated here from the
# count-derived VST matrices; cliques_step1/1b then build weighted_gene_pairs (the conservation-breadth
# table). Requires the ComPlEx_python checkout (COMPLEX_PY_REPO; https://github.com/natstreet/ComPlEx_python).
# Producers intentionally NOT staged here (every other src/ producer IS a stage above/below):
#   src/ComPlEx/ComPlEx.R           — R REFERENCE network implementation; the validated Python port
#                                     (run_complex_networks.sh) builds the networks the pipeline uses,
#                                     and no staged script consumes ComPlEx.R's outputs.
#   src/ComPlEx/run_tfdb_prediction.py — provenance step: submits proteomes to the LIVE PlantTFDB
#                                     web service (non-deterministic/external); its TF annotation is
#                                     deposited and read by figure3. Not part of automated reproduction.
#   src/ComPlEx/kaks_yn00.py        — runs via run_cross_species_dnds.sh (the cross_species_dnds stage).
#   src/lib/*.R                     — sourced helpers (go_enrichment.R, fig_palette.R), not standalone.
stage "build_complex_networks"         bash      src/ComPlEx/run_complex_networks.sh   # 4 networks via the Python port
stage "cliques_step1"                  "$R"      src/ComPlEx/cliques_step1.R           # networks -> co_expressologs
stage "cliques_step1b"                 "$R"      src/ComPlEx/cliques_step1b.R          # co_expressologs -> weighted_gene_pairs

# ── EVOLUTIONARY BACKBONES — within/cross-species Ka/Ks, expression divergence ─
stage "kaks_within_species_sd"         "$PY_BIO" src/ComPlEx/kaks_within_species_sd.py
stage "cross_species_ks"               "$PY_BIO" src/ComPlEx/cross_species_ks.py
stage "sd_pair_expression_divergence"  "$PY_SCI" src/ComPlEx/sd_pair_expression_divergence.py

# ── CO-EXPRESSION CONSERVATION — clique categories from the freshly rebuilt weighted_gene_pairs ─
stage "cliques_step2"                  "$R"      src/ComPlEx/cliques_step2.R

# ── PROMOTER TF / TE — FASTA extraction, TE presence, CHS3 motifs ──────────────
stage "extract_upstream_seqs"          "$PY_SCI" src/ComPlEx/extract_upstream_seqs.py   # needs softmasked genome assemblies
stage "pa_ps_promoter_te_presence"     "$PY_SCI" src/ComPlEx/pa_ps_promoter_te_presence.py
stage "chs3_promoter_motifs"           "$PY_SCI" src/ComPlEx/chs3_promoter_motifs.py   # Fig 6 motif stat (needs FIMO + upstream FASTA)


# ── INTEGRATION HUB — backbone_1to1 + category gene lists + TE covariate ───────
stage "build_testable_universe"        "$R"      src/ComPlEx/build_testable_universe.R   # ComPlEx nodes per comparison (testable genes)
stage "build_gene_coexpression"        "$R"      src/ComPlEx/build_gene_coexpression.R   # per-gene category + breadth from all co-expressologs
stage "build_sd_gene_classes"          "$R"      src/ComPlEx/build_sd_gene_classes.R     # SD classes: every block gene by N10 HOG
stage "sd_breadth_by_class"            "$R"      src/ComPlEx/sd_breadth_by_class.R       # breadth x SD-class table
stage "integration_analysis"           "$R"      src/ComPlEx/integration_analysis.R
stage "te_promoter_family_analysis"    "$PY_SCI" src/ComPlEx/te_promoter_family_analysis.py  # Fig 7 zte (needs repeat GFFs)

# ── CROSS-SPECIES dN/dS (YN00) — needs backbone_1to1 ──────────────────────────
PYTHON="$PY_BIO" stage "cross_species_dnds" bash src/ComPlEx/run_cross_species_dnds.sh

# ── CATEGORY UNIVERSE, ENRICHMENT, dN/dS-vs-breadth, popgen, PAV ───────────────
stage "build_category_universe"        "$PY_SCI" src/ComPlEx/build_category_universe.py
stage "build_network_degree"           "$PY_SCI" src/ComPlEx/build_network_degree.py
stage "tf_enrichment_by_category"      "$PY_SCI" src/ComPlEx/tf_enrichment_by_category.py     # Fig 3b context
stage "pnps_confound_analysis"         "$PY_SCI" src/ComPlEx/pnps_confound_analysis.py
stage "single_copy_dnds_breadth"       "$PY_SCI" src/ComPlEx/single_copy_dnds_breadth.py      # Fig 5a
stage "dnds_robustness_subsample"      "$PY_BIO" src/ComPlEx/dnds_robustness_subsample.py     # dN/dS robustness (PRANK codon + codeml M0 vs yn00); needs prank (PRANK_BIN) + codeml + genome CDS
stage "dnds_robustness_seeds"          "$PY_BIO" src/ComPlEx/dnds_robustness_seeds.py         # same over seeds 1-10 (~70 min); summary across draws
stage "degree_dnds_correlation"        "$R"      src/ComPlEx/degree_dnds_correlation.R        # Fig 7: hubness vs purifying selection
stage "pine_axis_replication"          "$R"      src/ComPlEx/pine_axis_replication.R          # reciprocal Scots pine: degree-dN/dS + Model A/B
stage "threshold_sensitivity"          "$PY_SCI" src/ComPlEx/threshold_sensitivity.py         # Supp Table S1
stage "not_coex_de_analysis"           "$R"      src/ComPlEx/not_coex_de_analysis.R           # Fig S mechanism inputs (spruce)
stage "not_coex_de_pine"               "$R"      src/ComPlEx/not_coex_de_pine.R               # reciprocal Scots pine not_coex confirmation
stage "no1to1_orphan_vs_expanded"      "$R"      src/ComPlEx/no1to1_orphan_vs_expanded.R      # orphan vs expanded-family split of the no-1:1 set
stage "no1to1_broad_species_class"     "$R"      src/ComPlEx/no1to1_broad_species_class.R     # N0 (27-species) novel-gain / lost-diverged / expanded split (angiosperm-aware)
stage "wood_clique_and_conditioned_pav" "$PY_SCI" src/ComPlEx/wood_clique_and_conditioned_pav.py
stage "stress_selection_enrichment"    "$R"      src/ComPlEx/stress_selection_enrichment.R    # selection enrichment (supp fig)
stage "enrichment_tests_extended"      "$R"      src/ComPlEx/enrichment_tests_extended.R
stage "pine_sd_classify"               "$PY_BIO" src/ComPlEx/pine_sd_classify.py               # pine SD gene classes (reciprocal axis)
stage "pine_sd_category_enrichment"    "$R"      src/ComPlEx/pine_sd_category_enrichment.R     # pine SD x category enrichment (Fig 5b pine)
stage "pav_category_bh"                "$R"      src/ComPlEx/pav_category_bh.R                # PAV BH within the 5-category family [not_coex p_bh]
PAV_DIR="${PAV_DIR:-data/pav_genome_wide}" stage "pav_genome_wide" "$R" src/ComPlEx/pav_genome_wide.R  # genome-wide PAV calls + category tests (Fig S5b, Model A, Tables S10/S12); inputs: pav_coverage_tables.tar.gz
stage "gwas_deg_overlap"               "$R"      src/ComPlEx/gwas_deg_overlap.R
stage "orthogroup_direction_concordance" "$R"    src/ComPlEx/orthogroup_direction_concordance.R  # Fig 2 directional concordance
stage "single_species_deg_fraction"    "$R"      src/ComPlEx/single_species_deg_fraction.R       # single-species DEG fraction 8.5/10.9

# ── CONSERVED DYNAMICS (Fig 4) + GO ENRICHMENT (single shared method) ─────────
stage "conserved_coexpression_dynamics" "$R"     src/ComPlEx/conserved_coexpression_dynamics.R
stage "coex_category_go"               "$R"      src/ComPlEx/coex_category_go.R               # Results-text GO
stage "overlap_set_go"                 "$R"      src/BioQA_DE/overlap_set_go.R                # Results-text GO
stage "subset_go"                      "$R"      src/ComPlEx/subset_go.R                      # Results-text GO
stage "deg_directional_go"             "$R"      src/ComPlEx/deg_directional_go.R             # Supp Table S2
stage "table1_2_conserved_dynamics_go" "$R"      src/tables/table1_2_conserved_dynamics_go.R # Table 1 (drought) + Table 2 (cold)

# ── INTEGRATIVE MODEL (feeds Supp Fig S6 regression) ──────────────────────────────────────────────────────────────────────────
stage "integrative_conservation_model" "$R"      src/ComPlEx/integrative_conservation_model.R
stage "integrative_models_summary"    "$R"      src/ComPlEx/integrative_models_summary.R   # ordinal + linear + Brant per term, both species

# ── JOINT DE MODEL, OVERLAP NULLS, ORTHOLOGUE RESPONSE, SD DATING (supplementary analyses) ─
stage "per_point_de_calls"             "$R"      src/BioQA_DE/per_point_de_calls.R           # per-gene per-point DE (Fig S2 / Table S3 logic)
stage "joint_de_1to1"                  "$R"      src/BioQA_DE/joint_de_1to1.R                # ~ species + condition + species:condition on 1:1 pairs
stage "joint_de_coverage"              "$R"      src/BioQA_DE/joint_de_coverage.R            # share of DE genes / categories in the 1:1 pairs
stage "joint_de_summed_og"             "$R"      src/BioQA_DE/joint_de_summed_og.R           # summed-orthogroup joint model
stage "coexpressolog_best_hit"         "$PY_BIO" src/ComPlEx/coexpressolog_best_hit.py       # co-expressologs vs best hit in non-1:1 orthogroups
stage "deg_pairwise_overlap"           "$R"      src/BioQA_DE/deg_pairwise_overlap.R         # within-species cross-tissue DEG overlap
stage "deg_overlap_vs_chance"          "$R"      src/BioQA_DE/deg_overlap_vs_chance.R        # same overlaps vs chance (hypergeometric)
stage "not_coex_orthologue_response"   "$R"      src/ComPlEx/not_coex_orthologue_response.R  # other-species response of not_coex DE genes
stage "deg_overlap_size_null"          "$R"      src/ComPlEx/deg_overlap_size_null.R         # orthogroup-size-aware null for Fig 2c / Table S3
stage "sd_ks_dating"                   "$PY_BIO" src/ComPlEx/sd_ks_dating.py                 # within- vs cross-species Ks of shared SDs

# ── REVISION ANALYSES: response trajectories (R2.3) and duplicate divergence by age (R1.1) ──
stage "ap109_response_trajectories"    "$R"      src/ComPlEx/ap109_response_trajectories.R   # Table S4 / Fig S3
stage "ap110_duplicate_divergence"     "$R"      src/ComPlEx/ap110_duplicate_divergence.R    # Table S9 / Fig S4 (needs build_sd_gene_classes)
# src/ComPlEx/ap110_shared_reads.py runs on the Salmon equivalence classes (micro) -> results/integration/ap110/shared_reads/
stage "ap110_shared_reads_summary"     "$R"      src/ComPlEx/ap110_shared_reads_summary.R    # read-mapping check by Ks
stage "revision_headline_values"       "$R"      src/ComPlEx/revision_headline_values.R      # response-trajectory and duplicate-divergence ranges quoted in the text
stage "selection_gene_relatives"       "$R"      src/ComPlEx/selection_gene_relatives.R      # testable Scots pine relatives of selection genes
stage "core_detection_matched_de"      "$R"      src/ComPlEx/core_detection_matched_de.R     # conserved core detected by matched-point DE
# Chance level of a co-expressolog call (family-preserving null): ap108_partner_chance.py --null family runs on HPC2N (4 comparisons x
# 100 draws; chunks joined by ap108_merge_parts.py) -> results/integration/ap108/family/ap108famsize_<comparison>.npz
stage "ap108_gene_chance"              "$PY_SCI" src/ComPlEx/ap108_gene_chance.py          # per-gene observed category + chance
stage "ap108_between_class_test"       "$R"      src/ComPlEx/ap108_between_class_test.R    # duplicate classes beyond chance, 3 scales
stage "sd_class_observed_expected"     "$R"      src/ComPlEx/sd_class_observed_expected.R  # observed / expected by class (Table S8)

# ── FIGURES — component producers + final assembly ────────────────────────────
stage "figure1ab_pca"                  "$R"      src/figures/figure1ab_pca.R                 # Fig 1a/b
stage "figure1c_deg_counts"            "$R"      src/figures/figure1c_deg_counts.R           # Fig 1c
stage "figure2ab_deg_overlap"          "$R"      src/figures/figure2ab_deg_overlap.R         # Fig 2a/b
stage "figure2c_orthogroup_overlap"    "$R"      src/figures/figure2c_orthogroup_overlap.R   # Fig 2c
stage "figure3_coexpressolog_tf"       "$R"      src/figures/figure3_coexpressolog_tf.R      # Fig 3 (co-expressolog UpSet + TF)
stage "figure4_conserved_dynamics"     "$R"      src/figures/figure4_conserved_dynamics.R    # Fig 4
stage "figure5_dnds_evolution"         "$R"      src/figures/figure5_dnds_evolution.R        # Fig 5 (dN/dS vs conservation)
stage "figure6_chs3_case_study"        "$R"      src/figures/figure6_chs3_case_study.R       # Fig 6 (a/b/c)
stage "figureS6_integrative_model"      "$R"      src/figures/figureS6_integrative_model.R     # Supp Fig S6 (regression, demoted from main Fig 7)
stage "figureS1_physiology"            "$R"      src/figures/figureS1_physiology.R           # Supp Fig S1
stage "figureS2_timing"                "$R"      src/figures/figureS2_timing_deg_fraction.R  # Supp Fig S2 + Supp Table S3 (timing)
stage "figureS3_response_trajectories" "$R"     src/figures/figureS3_response_trajectories.R # Supp Fig S3
stage "figureS4_duplicate_divergence"  "$R"      src/figures/figureS4_duplicate_divergence.R  # Supp Fig S4
stage "figureS5a_notcoex_mechanism"    "$R"      src/figures/figureS5a_notcoex_mechanism.R   # Supp Fig S5a
stage "figureS5b_pav_enrichment"       "$R"      src/figures/figureS5b_pav_enrichment.R      # Supp Fig S5b
stage "figureS8_chs_phylogeny"         "$R"      src/figures/figureS8_chs_phylogeny.R        # Supp Fig S8
stage "assemble_figures"               "$R"      src/figures/assemble_figures.R              # composes final Figure*/FigureS* PDFs
stage "figure7_axis_integration"       "$PY_SCI" src/figures/figure7_axis_integration.py # Fig 7 (conceptual axis; reads Table S7 + selection + Model A)

# ── TABLES — main-text (Table 1/2 built above by table1_2_...) + supplementary ─
stage "table_s1_go"                    "$R"      src/tables/table_s1_go_enrichment.R                # Supp Table S1 (GO of DEGs)
stage "table_s2_de"                    "$R"      src/tables/table_s2_de_results.R                   # Supp Table S2 (DE lists; S3 timing = figureS2 stage)
stage "table_s4_trajectories"          "$R"      src/tables/table_s4_response_trajectories.R        # Supp Table S4 (response trajectories)
stage "table_s5_conserved_go"          "$R"      src/tables/table_s5_conserved_coexpressolog_go.R   # Supp Table S5 (conserved co-expressolog GO)
stage "table_s6_category_go"           "$R"      src/tables/table_s6_coexpression_category_go.R     # Supp Table S6 (co-expression category GO)
stage "table_s7_dnds"                  "$R"      src/tables/table_s7_dnds_yn00.R                    # Supp Table S7 (dN/dS YN00)
stage "table_s8_duplicate_categories"  "$R"      src/tables/table_s8_duplicate_categories.R       # Supp Table S8 (duplicates x categories)
stage "table_s9_duplicates"            "$R"      src/tables/table_s9_duplicate_divergence.R         # Supp Table S9 (duplicate divergence by age)
stage "table_s11_threshold"             "$R"      src/tables/table_s11_threshold_sensitivity.R        # Supp Table S11 (threshold sensitivity)
stage "table_s10_gene_axis"             "$R"      src/tables/table_s10_gene_axis_classification.R     # Supp Table S10 (per-gene conservation-divergence axis)
stage "table_s12_test_statistics"       "$R"      src/tables/table_s12_test_statistics.R              # Supp Table S12 (test statistics)

echo "=========================================================================="
echo "reproduce_paper.sh finished: $ok OK, $fail FAILED.${failed_stages:+  failed:$failed_stages}"
echo "Full log: reproduce_paper.log"

# NOTE: Figure 7 is a hand-drawn schematic (no producer); its underlying numbers come
# from the integration result tables (results/integration/). Table 1/Table 2
# are both produced by conserved_dynamics_go (drought / cold rows). The ComPlEx network
# layer (the four networks + co_expressologs + weighted_gene_pairs) is regenerated here
# from the VST matrices (build_complex_networks -> cliques_step1 -> cliques_step1b), not loaded
# from the deposit — the deposited copies are a cross-check target, not a trusted input.
[ "$fail" -eq 0 ]
