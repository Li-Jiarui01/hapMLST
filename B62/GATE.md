# hapMLST ReadLink RC2 | Adaptive ranking

RC2 changes the default of readlink_call.py and call_bam to auto. Explicit --mode fixed and --mode linked remain the RC1 arms. The parent tag is readlink-rc1-20261223. No weights were changed. B62/READLINK.md describes the parent features, likelihood and references. RC2 Open extends the database interface. See [OPEN_LOSO.md](OPEN_LOSO.md) for the current registry and LOSO procedure.

## Inference on fat04

Run in the B62 directory with a new TSV path. Either omit the mode or specify it explicitly.

```bash
R=/datapool/bioinfo/lijr/project/20190514_MLST/result2612
D="$R/02_reference_DB/hapMLST_DB"
Q="$R/03_simulated_reads/simu_reads/ecoli/mixed_simulated_data/Uniform2ST_20x_rep3"
python3 readlink_call.py --mode auto --species ecoli --sample example --db-root "$D" --fastq "${Q}_R1.fq.gz" "${Q}_R2.fq.gz" --out example.auto.tsv
```

For a sorted, indexed BAM on the same reference replace --fastq and the two paths with --bam and its path. Supply the matching reference database separately. No reads or genomes are distributed with this archive.

## Policy and audit fields

* gate_median_depth is the median depth across covered unique target coordinates after mapping and overlapping-mate handling. Missing coordinates are excluded from depth and counted in gate_breadth. The program never uses a depth token in a filename or the truth.
* At 40 or above retain the B62 ranking and avoid construction of the expanded phase features. Below 5, below 90% coordinate breadth or with any missing locus, keep the fixed branch and the usual conservative QC. Zero coverage yields an explicit no-call.
* At [5,40) with sufficient coverage, consider fragments overlapping at least two coordinates variable among expanded candidates and with unequal mismatch counts across those candidates. Require at least 20 such observations and at least 10% of fragments with one or more candidate-variable observations. gate_discriminating and gate_fraction show the count and denominator-normalized support. NA means the support computation was skipped. These guards are engineering settings and are not calibrated clinical cutoffs.
* ranking_mode records fixed, linked or none. gate_reason records the decision. A fixed decision keeps fragment-level abundance inference wherever identifiable. Probability scores are not abundance. Use status and resolved_ST to distinguish conservative reports from raw candidate lists. Both selection and quantification follow the respective RC1 arm, including its definition of variable coordinates.

## Validation

From B62, set W to the RC1 workspace (with archive, archive_features, remapped and the original score tables), D to the reference root, R to result2612 and T to an unused output directory. The RC1 caches may also be reconstructed with reproduce_link.sh. Python dependencies match RC1. The packaged results can be inspected without these large inputs.

```bash
mkdir -p "$T/final"
python3 test_gate.py "$W" "$T" "$D"
python3 gate_replay.py "$W" "$T" "$D"
python3 gate_summary.py "$W" "$T"
python3 gate_stress.py "$W" "$T" "$D"
python3 gate_stress.py "$W" "$T" "$D" check
python3 gate_fastq.py "$R" "$T/final"
python3 verify_auto.py "$W" "$T" "$D"
```

The held-out replay computes fresh BAM calls. The CV comparison applies the observation-only selector to existing paired predictions from grouped out-of-fold classifiers. The CV fixed scores come from fold-specific 62-feature fits. The held-out fixed scores use the pinned B62 classifier. No models are trained by RC2. Sensitivity rows in cutoff.tsv use depth alone. Results from the exploratory 70 setting are separated in pilot70. The RC2 release uses CUT=40. The additional thinning experiments sample archived molecules jointly at all covered bases, conditional on the original mapping. The 915-parent panel excludes the 115 pilot sample IDs but may contain some of the same ST combinations. Neither constitutes independent external validation.
