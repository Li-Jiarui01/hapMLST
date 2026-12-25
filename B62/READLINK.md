> RC2 uses --mode auto by default. See [GATE.md](GATE.md) for the decision rule, audit fields and validation. This file describes the RC1 branches.

# hapMLST read-level haplotypes | 2026-12-23

Research branch based on B62-open-20261221 (216e521). The original b62.py and models are unchanged. Use readlink_call.py for linkage-aware runs. The original RC1 evaluation covered ecoli, efae, kpn and sau. See [OPEN_LOSO.md](OPEN_LOSO.md) for the RC2 Open registry. No changes to the deployed binary, historical results or manuscript.

## Running the two modes

Run in the B62 subdirectory. Set DB to the matching database parent containing the species directories with ref.fna, BWA indexes, gene_directions.tsv and all_ST.pos. Use a fresh TSV output. Example on fat04:

```bash
R=/datapool/bioinfo/lijr/project/20190514_MLST/result2612
DB="$R/02_reference_DB/hapMLST_DB"
Q="$R/03_simulated_reads/simu_reads/ecoli/mixed_simulated_data/Uniform2ST_20x_rep1"
python3 readlink_call.py --mode fixed --species ecoli --sample Uniform2ST_20x_rep1 --db-root "$DB" --fastq "${Q}_R1.fq.gz" "${Q}_R2.fq.gz" --out new_fixed.tsv
python3 readlink_call.py --mode linked --species ecoli --sample Uniform2ST_20x_rep1 --db-root "$DB" --fastq "${Q}_R1.fq.gz" "${Q}_R2.fq.gz" --out new_linked.tsv
```

The alternative input is --bam with a sorted indexed BAM aligned to the exact reference. FASTQ mode uses bwa mem, samtools view, sort and index. Tested with Python 3.7.7, pysam 0.19.0, samtools 1.12 and BWA 0.7.17. See requirements-tested.txt for the numerical stack. Check all_ST.pos against the pinned hash. The supplied reference FASTA and strand file must match that coordinate system. The package does not include FASTQs, BAMs or external reference genomes.

## Method

1. Collect primary MAPQ >=20 observations using aligned CIGAR pairs. Skip duplicate and QC-failed records. Convert reverse genes to the scheme orientation and omit bases with reported quality below 13. Within a locus merge proper mates by read group, template name and endpoints. Overlaps vote once, discordant overlapping calls are masked. A missing quality string is accepted. No linkage is inferred between loci.
2. Rebuild site counts from these observations and run a vectorized initial filter, residual candidate expansion and joint fit (37+25 features). Initial screening is skipped with incomplete coverage. This front end differs from the historical mpileup / Perl preprocessing. Never mix baseline scores across front ends.
3. In linked mode (development default), compute 14 further features from fragments with at least two candidate-variable coordinates. Reconstruct categorical states by reversing the reference column flips and collapsing all allele columns belonging to the same coordinate. For fragment f and candidate i use Lfi = max(1e-8, (0.005/0.995)^(mfi - min_j mfj)), where m counts disagreements. The common floor and fixed substitution rate are modeling choices. Features include relative support, fit of a candidate mixture, conditional substitutions and fragment depth. An exact-match fraction is a feature only. The 76-feature gradient-boosted classifier selects a prefix by the original expected-F1 rule. Without multi-site evidence use a fold-compatible 62-feature site model. The locked weights reside in models/readlink.
4. In fixed mode (post hoc), the pinned locked/general B62 classifier determines the ST set from the new counts and the 62 features. Compute haplotypes only on variable coordinates of the selected set. No linkage-based reranking. This preserves the matched-input B62 identities.
5. Fit relative abundance conditional on the selected STs by maximizing the sum over physical fragments of log(sum_i abundance_i Lfi). One informative molecule contributes once, including single-site evidence. Constant likelihood rows drop out. Use multiplicative EM, with constrained optimization for residual optimality gaps. Fall back to site EM if no discriminating multi-site fragment is available. In linked mode the span is defined against all expanded candidates. In fixed mode it is defined against selected candidates. The two corresponding support counts have different denominators. The original site-rank diagnostic is retained conservatively.
6. Report prob separately from conditional relative_abundance. QC marks reference ties, coverage ties, rank deficiency, nearly zero mass and fit checks. Only resolved_ST is a conservative reportable identity. Confidence is uncalibrated. The mutation-free and no-coverage branches do not establish a pure isolate. A failed input raises an error.

## Reproduction

Run bash reproduce_link.sh /absolute/path/to/result2612 /absolute/path/to/new_run from the B62 folder on a matching host. It expects the parent reference directory included in the Git tree. The original run executed these stages separately. The wrapper has been syntax checked. It remaps 94 planned pairs and one extra recovery pair, reconstructs the 2259-sample numerical panel, fits on training partitions, validates the locked split, runs secondary comparisons and rechecks predictions. Large caches remain outside Git. The CLI uses the packaged locked weights. freeze.py is only needed to export newly fitted model files in a development checkout.

All splits use species and truth ST combination for grouping. train, test and excluded roles are in validation/training_split.tsv. The additional CV results overlap the fixed split. Neither the secondary fixed-emitter analysis nor depth strata are an independent test cohort. The shuffled ranker is retrained on scrambled fragments with fixed marginal counts. The shuffled abundance experiment breaks physical linkage within each sample. Only one permutation seed was used. All measures are for simulated samples. No real-world clinical performance was assessed.

