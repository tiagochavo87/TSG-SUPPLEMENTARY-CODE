# Tumor suppressor gene inactivation and its copy-number context — analysis code

This repository contains the analysis code for the supplementary study on tumor
suppressor gene (TSG) inactivation in multiple myeloma, using the MMRF CoMMpass
cohort. It accompanies the supplementary methods and results document and provides
the exact scripts used to produce the inactivation analyses, the loss-of-function
versus copy-number co-occurrence tests, and the associated figures and tables.

The code is released so that every reported number, figure, and table can be traced
back to a script and its inputs. Nothing in the analysis is imputed or hand-entered:
all values derive from the source files listed below.

## Repository layout

```
TSG-SUPPLEMENTARY-CODE/
├── README.md
├── requirements.txt
├── .gitignore
├── docs/
│   └── supplementary_methods_results_TSG.md   Supplementary methods and results
└── scripts/
    ├── tsg_inactivation_analysis.py           Core analysis (Approaches 1 and 2)
    ├── tsg_tabela_completa.py                 Excel tables with mutational burden
    ├── tsg_km3_sem_filtro.py                  Kaplan-Meier, Approach 3 (no filter)
    ├── tsg_lof_vs_cnvs.py                     LoF x CNV co-occurrence (per-family FDR)
    ├── fig_barras_lof_cnv.py                  Bar plots (TP53, ATM, RB1)
    ├── fig_km_composta_4paineis.py            Composite 2x2 Kaplan-Meier figure
    └── top_regioes_biologicas_tsg.py          Top recurrent regions, artifact-filtered
```

## Data sources

The scripts expect the following inputs, all produced by the upstream CoMMpass
processing pipeline (GRCh38 / hg38). Paths are configured at the top of each script.

| Input | Description |
|-------|-------------|
| `Cosmic_CancerGeneCensus_v104_GRCh38.tsv.gz` | COSMIC Cancer Gene Census v104, Tier 1 autosomal TSGs and their coordinates |
| `combined_cnvs_filtrado_somatica.txt` | Per-patient somatic CNV segments (real start/end, used for the 5 Mb focal/broad split) |
| `MMRF-Commpass_somaticmutations_all.xlsx` | Somatic mutations; only high-confidence loss-of-function variants are used |
| `os_df_patient_level.tsv` | Patient-level clinical and overall-survival data |
| `cytoBand_hg38.tsv` | Cytogenetic bands, used to define classical secondary CNVs by band |
| `cnv_recurrence_by_cytoband.tsv` | Cohort recurrence by band, used to derive the empirical top recurrent CNVs |

## Key analytical definitions

These definitions are shared across the scripts and are described in full in the
supplementary methods.

A loss-of-function (LoF) mutation is restricted to high-confidence protein-truncating
variants: stop gained, frameshift, splice donor, splice acceptor, stop lost, and
start lost. Missense and inframe variants are excluded because their functional effect
is uncertain.

Inactivation is characterized under two definitions. Approach 1 (strict allelic loss)
uses copy number alone: monoallelic is a heterozygous deletion, biallelic is a
homozygous deletion. Approach 2 (combined inactivation, comparable to Maura et al.)
adds LoF mutations: biallelic is a homozygous deletion, or a heterozygous deletion
plus at least one LoF mutation, or two or more LoF mutations. Approach 3 repeats
Approaches 1 and 2 without the wild-type-fraction filter and is used only as a
sensitivity analysis; genes that fall inside high-frequency deletion blocks (for
example NOTCH2) are flagged in the corresponding figures.

Deletions are split into focal (smaller than 5 Mb) and broad (5 Mb or larger) using
the real segment size, following Maura et al. Monoallelic and biallelic states are
given equal weight; genes with fewer than 10 biallelic events have the biallelic
result marked as not evaluable rather than dropped.

For the co-occurrence analysis, the Benjamini-Hochberg correction is applied within
each hypothesis family separately: a confirmatory family (TSGs against the three
classical secondary CNVs) and an exploratory family (TSGs against the cohort's own
top recurrent deletions and gains).

## How to run

Create an environment and install the dependencies:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Set the input and output paths at the top of each script, then run them in the order
below. Later scripts reuse the per-patient and Cox tables written by the first one, so
the order matters.

1. `tsg_inactivation_analysis.py` — produces the per-patient status tables, the
   summaries, and the Cox results for Approaches 1 and 2. Run this first; everything
   else depends on its output.
2. `tsg_tabela_completa.py` — reads the Cox tables and adds the mutational-burden
   columns, writing the formatted Excel tables.
3. `tsg_lof_vs_cnvs.py` — runs the LoF-versus-CNV co-occurrence tests with per-family
   FDR and writes the co-occurrence table.
4. `top_regioes_biologicas_tsg.py` — filters technical artifacts and annotates the top
   recurrent regions with COSMIC TSGs.
5. `fig_km_composta_4paineis.py` — builds the composite 2x2 Kaplan-Meier figure from
   the tables produced in step 1.
6. `tsg_km3_sem_filtro.py` — builds the Approach 3 Kaplan-Meier panels.
7. `fig_barras_lof_cnv.py` — builds the bar plots from the co-occurrence table
   produced in step 3.

## Script reference

**tsg_inactivation_analysis.py** — the core analysis. Classifies every patient as
wild-type, monoallelic, or biallelic for each TSG under Approaches 1 and 2, splits
deletions into focal and broad, and fits Cox proportional-hazards models for overall
survival. Outputs the per-patient tables, summaries, Cox results, and a Kaplan-Meier
figure for each approach.

**tsg_tabela_completa.py** — reads the Cox tables from the core analysis and enriches
them with four mutational-burden columns per gene (patients with LoF, total LoF
events, patients with any non-synonymous mutation, total non-synonymous events).
Writes the formatted Excel tables with grouped colored headers.

**tsg_km3_sem_filtro.py** — Kaplan-Meier curves for Approach 3 (no wild-type-fraction
filter), reading only pre-computed per-patient status, clinical data, and Cox results.
Genes inside high-frequency deletion blocks are flagged with a caution banner.

**tsg_lof_vs_cnvs.py** — tests, for each TSG with a LoF mutation, whether that mutation
co-occurs with classical secondary CNVs and with the cohort's empirical top recurrent
CNVs. Because the mutation call is independent of the CNV's location, this avoids the
trivial co-occurrence by physical proximity that affects allelic loss. Uses Fisher's
exact test with per-family Benjamini-Hochberg correction and flags co-localized pairs.

**fig_barras_lof_cnv.py** — bar plots in the style of Wobst et al., for TP53 against
del(17p13), ATM against del(1p32), and RB1 against del(17p13). Each panel compares the
fraction of patients carrying the deletion between wild-type and LoF-mutated cases, and
reports both the raw p-value and the per-family q-value. All values are read from the
co-occurrence table.

**fig_km_composta_4paineis.py** — composite figure with one panel per approach: CDKN2C
under Approaches 1 and 2, and NOTCH2 under Approaches 3a and 3b (flagged). Statistics
are placed below each panel to avoid overlapping the survival curves.

**top_regioes_biologicas_tsg.py** — identifies the top recurrent regions after removing
technical artifacts (pericentromeric regions, immunoglobulin and TCR loci, sex
chromosomes) and annotates each retained region with the COSMIC TSGs it contains.

## Notes on reproducibility and conventions

Some intermediate files carry Portuguese column values (for example the per-patient
status labels) because they mirror the upstream pipeline output. The scripts read
these values as-is and translate them only for display, so changing them is not
necessary and would break the join with the pipeline tables.

The scripts are written for a Windows environment and use PowerShell-style paths.
Adjust the path variables at the top of each file to match your setup.
