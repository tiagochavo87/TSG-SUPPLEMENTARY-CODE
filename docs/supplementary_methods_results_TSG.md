# Supplementary Methods and Results — Tumor suppressor gene inactivation and its copy-number context

## Supplementary Methods

### Gene set and event definitions

Tumor suppressor genes (TSGs) and their GRCh38 coordinates were drawn from the COSMIC Cancer Gene Census v104, restricted to Tier 1 genes on autosomes (258 genes). Sex chromosomes were excluded to avoid the bias introduced by hemizygosity in male patients.

Copy-number state at each gene locus was taken from the per-patient CNV segments and scored as heterozygous deletion (one copy) or homozygous deletion (zero copies). For every deletion overlapping a gene we recorded the size of the underlying segment and classified the event as focal (<5 Mb) or broad (≥5 Mb), following the size threshold used by Maura et al.

A somatic mutation counted only when it caused unambiguous loss of function (LoF): stop-gain, frameshift, splice donor or acceptor loss, and start- or stop-codon loss. Missense and in-frame variants were excluded from the LoF definition, since their functional consequences are uncertain, and were tabulated separately as point-mutation burden.

### TSG inactivation: two definitions

We assessed inactivation under two complementary definitions. In the first (strict allelic loss), only copy number was considered: monoallelic for a heterozygous deletion and biallelic for a homozygous deletion. In the second (combined inactivation), following Maura et al., a gene was called biallelic when it carried a homozygous deletion, a heterozygous deletion together with a LoF mutation, or two or more LoF mutations; a single event was called monoallelic.

For each gene with at least ten patients in a given group, we fitted a Cox proportional-hazards model for overall survival with the wild-type as reference, estimating the hazard ratio for the monoallelic and biallelic states independently. Monoallelic and biallelic states were treated with equal weight; when the biallelic group did not reach the minimum size, only the monoallelic state was tested. Models were fitted overall and, separately, restricted to focal events and to broad events. All p-values were corrected together by the Benjamini-Hochberg procedure, with significance at q ≤ 0.05.

### Co-occurrence between TSG mutation and copy-number alterations

We then tested whether LoF mutation of a TSG co-occurred with copy-number alterations (CNVs), examining two sets of CNVs in parallel. The first held the three secondary alterations with established prognostic relevance in myeloma — del(1p32), 1q gain (1q21), and del(17p13) — each defined by its cytogenetic band from the UCSC cytoBand file (hg38). The second was data-driven: from per-band recurrence we removed regions of technical or physiological origin (pericentromeric bands, the IGH locus at 14q32, and the sex chromosomes) and kept the ten most frequent deletions and the ten most frequent gains.

For each TSG mutated by LoF in at least five patients, we tested its association with every CNV using Fisher's exact test. We tested the mutation rather than allelic loss, because a gene and a deletion that physically overlap will co-occur by construction rather than by biology. Benjamini-Hochberg correction was applied separately within two hypothesis families: a confirmatory family limited to the three pre-specified classical secondary alterations, and an exploratory family covering the data-driven recurrent alterations. We treated q ≤ 0.05 as significant. Pairs in which the gene lies within the tested region were flagged, since they do not represent an independent association.

## Supplementary Results

### TSG inactivation and overall survival

Among the 258 autosomal TSGs, allelic loss was frequent, as expected from the high prevalence of broad deletions in the myeloma genome. Under strict allelic loss, homozygous deletion of CDKN2C (1p32.3) was the only biallelic event associated with significantly shorter overall survival after correction (hazard ratio 7.47; q < 0.001; n = 20 biallelic patients). The effect was confined to focal events (hazard ratio 7.29; q < 0.001), with no measurable contribution from broad deletions. This pattern indicates loss directed at the gene locus rather than a consequence of an extensive chromosomal deletion.

Under combined inactivation (CNV plus LoF mutation), CDKN2C remained the significant biallelic finding (hazard ratio 5.23; q < 0.001; n = 23), again restricted to focal events (hazard ratio 7.25; q < 0.001). Two other genes are worth noting. Biallelic RB1 inactivation (13q14) showed a hazard ratio of 2.16 with 40 biallelic patients, falling just short of the significance threshold (p = 0.005; q = 0.051); the wild-type fraction was 0.57, so this is not an artifact of a block deletion. TP53, by contrast, reached neither threshold: by copy number alone a single patient carried a homozygous deletion, and the combined definition yielded only 8 biallelic patients, too few for a stable estimate. The contrast is informative — RB1 is limited by effect size near the boundary rather than by event count, whereas TP53 is limited by the rarity of complete biallelic loss under a strict LoF criterion, consistent with its usual inactivation through heterozygous deletion paired with a missense mutation.

### Co-occurrence between TSG mutation and CNVs

The confirmatory family comprised 60 tests between TSG LoF mutations and the three classical secondary alterations; the exploratory family comprised 400 tests against the cohort's recurrent alterations (20 TSGs with at least five LoF-mutated patients). No association survived Benjamini-Hochberg correction in either family. Two associations did appear in the expected direction within the confirmatory family. Among the 11 patients with a TP53 LoF mutation, del(17p13) was present in 6 (54.5%), versus 21.0% of patients without such a mutation (odds ratio 4.5; uncorrected p = 0.016; q = 0.24); because TP53 lies within 17p13, this pairing was flagged as co-localized and partly reflects the two-hit mechanism at a single locus. ATM LoF mutation was more frequent in patients with del(1p32) (5 of 8; 62.5% vs 16.8%; odds ratio 8.3; uncorrected p = 0.005; q = 0.24); since ATM lies on 11q, distant from 1p32, this association is independent of physical overlap. In both cases only a handful of patients carried the LoF mutation (11 for TP53, 8 for ATM), which limits power even with per-family correction.
