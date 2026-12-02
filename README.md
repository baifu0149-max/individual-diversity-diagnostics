# Individual Diversity Diagnostics

Measure how variant selection and genotype masking change individual heterozygosity ranks. Supply a VCF or per-chromosome counts to estimate split-half reliability, check for associations with sequencing depth, and compare shortlists against matched or equally sized random panels.

Version 0.1.2. Maintainer WYK. [MIT license](LICENSE).

## Quick start

Python 3.10 or newer is required. All files in `example/` are synthetic.

```sh
python -m pip install -r requirements.txt
python -B selftest.py
python -B test_field_audit.py
python -B analyze_counts.py --counts example/counts.tsv --samples example/samples.tsv --output counts_results
```

The self-tests run the command-line entry points on temporary synthetic inputs. They compare results with independently computed counts, small exact enumerations, and reproducibility checks. Each analysis writes to a new output directory.

## Audit and scan a VCF

```sh
python -B audit_vcf_fields.py --vcf example/quality_fields.vcf --output field_audit
python -B scan_vcf.py --vcf example/cohort.vcf --samples example/samples.tsv --contigs example/contigs.txt --output scan_results
python -B analyze_counts.py --counts scan_results/per_chrom_animal.tsv --samples example/samples.tsv --output rank_results
```

The field audit reports valid, missing, and invalid `DP`, `GQ`, and `RGQ` values by reported genotype class. It records the pass counts for GQ 20 and GQ 30, keeping zero and missing scores separate. Reference confidence (`RGQ`) is reported separately. The scanner uses native `GQ` and does not substitute a score from another field.

The scanner accepts plain or gzip-compressed VCFs with per-sample `GT`, `DP`, and `GQ`. It considers biallelic A/C/G/T SNPs with PASS or unset FILTER status on the listed contigs. Sample identifiers must match the metadata. Results include genotype retention curves by observed depth and genotype class in `gq_by_dp_gt.tsv` and `gq_pass_rates.svg`.

| Panel | Definition |
| --- | --- |
| `primary` | DP ≥ 5 and GQ ≥ 20. Retain sites with at least 95% qualifying calls in every group and polymorphic qualifying genotypes across groups. |
| `gq30_only` | Apply the same site rule with GQ ≥ 30. |
| `strict` | Start from the primary panel. Require DP ≥ 8 and GQ ≥ 30 in at least 98% of each group. Keep qualifying sites even if masking makes them monomorphic. |
| `paired` | Use the strict sites with primary genotype thresholds. |

## Analyze counts from another caller or panel

The count file is tab-separated and may be gzip-compressed. Supply one row per chromosome, sample, and panel, including zero counts.

| File | Columns |
| --- | --- |
| Counts | `chrom`, `herd`, `sample`, `panel`, `called`, `het` |
| Samples | `sample`, `herd` (or `population`), `depth` |

`called` counts accepted diploid genotypes. `het` is the number of heterozygotes among them. Independent sample-level depth estimates allow adjustment for the depth–heterozygosity relationship. A minimum of two contigs is required.

`panel_summary.tsv` summarizes the Spearman correlations between chromosome halves and the correlations between depth-adjusted rank residuals. Each group uses the same set of splits for every panel. The default uncertainty interval resamples individuals within groups, conditional on the observed loci and partitions. Use an appropriate cluster resampling design if close relatives are included and the inference requires accounting for kinship.

`panel_comparisons.tsv` reports overlap of the top-ranked lists and the hypergeometric expectation under uniform relabeling. Ties at the top-list cutoff are retained. `overlap_null.tsv` gives the null distribution. `per_animal.tsv` and `split_details.tsv` provide the corresponding estimates and partition-level results. An undefined estimate appears as `NaN`.

## Matched and equally sized random panels

```sh
python -B random_panels.py --genotypes example/genotypes.npy --chromosomes example/chromosomes.npy --samples example/samples.tsv --target-indices example/target_indices.npy --output random_panels
python -B random_panels.py --genotypes example/genotypes.npy --chromosomes example/chromosomes.npy --samples example/samples.tsv --target-indices example/target_indices.npy --strata example/discovery_strata.npy --output matched_panels
python -B analyze_counts.py --counts random_panels/per_chrom_animal.tsv.gz --samples example/samples.tsv --output random_diagnostics
```

The genotype matrix has loci in rows and samples in the metadata order in columns. Values 0, 1, and 2 are alternate-allele dosages, with −1 for missing calls. Contig labels and optional strata align with the matrix rows. Target indices are unique zero-based row numbers. Draws are without replacement within each replicate and may include target sites when those sites occur in the source pool.

Choose any matching strata using the intended discovery design. For example, chromosome and allele-frequency categories calculated in the discovery sample can control for genomic composition while evaluating the ranks in held-out individuals.

## Interpretation and reproducibility

Chromosome split-half agreement measures internal consistency conditional on the panel and samples. Use independent high-depth or orthogonal genotypes to evaluate accuracy. Genotype-quality scores can depend on read depth, call mode, and genotype class, so audit scores before choosing a threshold. Use an equal-size random control when comparing the repeatability of panels with different numbers of markers.

`retention_model.py` evaluates the conditional count distribution under an independent-read model. `verify_methods.py` checks the analytical calculations. The package contains analysis code, synthetic examples, and test code. It contains no study genotypes or study results.
