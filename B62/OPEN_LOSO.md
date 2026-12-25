# RC2 Open | ReadLink inference and four-species validation

The entry point is readlink_call.py. Use an independent process per reference root. Keep the database immutable during a run. Model files under models/ are unchanged from readlink-rc2-20261223. The optional validation_models directory in the results contains fold-specific trees for audit only. Inference never searches this directory.

## Interface

Specify --species, --sample, --db-root, --out and one of --bam or --fastq R1 R2. Use a new output filename. The Python API is readlink_call.call_bam(sp, sample, bam, dbroot, mode='auto'). See GATE.md for the default auto rule and READLINK.md for historical branches. Provide an indexed coordinate-sorted BAM, or supply paired FASTQ with a matching ref.fna and BWA indexes under the scheme directory. The caller requires the same reference sequence, coordinates and orientation as the database. BAM contig names and interval bounds are checked. This does not prove sequence identity.

| Accepted aliases | Directory | Training status |
| --- | --- | --- |
| ecoli | Escherichia_coli_achtman | trained, 7 loci |
| kpn | Klebsiella_pneumoniae | trained |
| efae | Enterococcus_faecium | trained |
| sau | Staphylococcus_aureus | trained |
| sen, salmonella | Salmonella_enterica | unvalidated |
| smit, mitis | Streptococcus_mitis | unvalidated |
| sep, sepid | Staphylococcus_epidermidis | unvalidated |
| pae, paer | Pseudomonas_aeruginosa | unvalidated |
| kox | Klebsiella_oxytoca | unvalidated |
| ecoli8 | Escherichia_coli | unvalidated, 8 loci |

Registered directory names also work as aliases. For registered schemes, embedded matrices are authoritative. Supply exact matching all_ST.pos and gene_directions.tsv in the named directory. Asset checksums and the layout file hashes in assets/readlink_layout.json are enforced. To supply a new database, use a distinct subdirectory name beginning with an alphanumeric character and containing only ASCII letters, digits, dots, underscores or hyphens. Use the exact case for a custom name. A registered name selects the registered scheme.

* all_ST.pos lists contig, positive 1-based position and uppercase alternate base per row without a header.
* gene_directions.tsv has a header, then contig, inclusive start and end, and forward or reverse. Each position must belong to one interval. Each interval must have targets.
* final_matrix.tsv contains an ST identifier column followed by binary columns named contig_position_base. Each ST must have at most one alternative per coordinate. Identifiers must remain unique after underscore removal. The file is only required for custom schemes.

The output adds requested_mode, scheme and transfer. Check ranking_mode for the executed auto arm and reference_id for the reference fingerprint. The unvalidated_scheme flag persists at every confidence level. No training is required for inference. Relative abundances are within a specified scheme. A zero-coverage result is retained. Do not interpret unresolved rows as confirmed calls.

## Reproduction on fat04

Run under Linux with fork and assertions enabled. Tested with Python 3.7.7, NumPy 1.21.6, SciPy 1.7.3, pysam 0.19.0 and scikit-learn 1.0.2. Also requires BWA and samtools for the FASTQ path. Run from B62 with the adjacent reference directory. External read archives, training caches, reference genomes and indexes are required for a fresh run. Scripts use separate processes to isolate validation trees from deployed weights.

```bash
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
H=/datapool/home/lijr
W=$H/hapMLST_link_20261223
T=$H/hapMLST_gate_20261223
D=/datapool/bioinfo/lijr/project/20190514_MLST/result2612/02_reference_DB/hapMLST_DB
O=$(mktemp -d "$H/rc2_recheck.XXXXXX")
python3 test_gate.py "$W" "$O" "$D"
python3 tools/test_open.py
python3 test_readlink_open.py "$D"
python3 gate_replay.py "$W" "$O" "$D"
python3 rc2_loso.py "$W" "$T" "$O" "$D" "$H/hapMLST_FrontEval_20261217.QzA04Y" "$H/hapmlst_F3_eval_20261217.Dw3ZBc"
python3 loso_summary.py "$O" "$T"
python3 loso_replay.py "$W" "$O" "$D"
```

The cv panel fits both views from the rebuilt features. Its reference uses the original grouped five folds. The test panel reconstructs the historical locked fixed classifier from verified 37+25 feature caches and the linked classifier from rebuilt features. Both original pooled trees must match the frozen models. The corresponding LOSO fits drop all records of the held species. The gate and the candidate generator, including the original ecoli cap, are held constant. No adaptation of hyperparameters to held-out scores was performed. These are retrospective tests of the learned ranking weights. The test samples are a subset of cv. See results/ for assignments, model checksums, paired predictions, intervals and BAM verification.
