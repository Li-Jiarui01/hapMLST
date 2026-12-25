---
name: hapmlst
description: "Run or audit the frozen hapMLST RC2 Open release (2093e753) for research MLST sequence typing and within-scheme ST abundance from paired FASTQ or indexed BAM. Use for hapMLST 单样本分型、批量调用、ST 相对丰度、覆盖度与置信度汇总、结果复核. Exclude generic manuscript editing, species discovery and model training."
---

# hapMLST · Haplotype-informed multilocus sequence typing

Use the frozen distribution `hapMLST_2093e753` with tag `readlink-rc2-open-20261223`. Use [scripts/run_hapmlst.py](scripts/run_hapmlst.py) from this directory. It launches `B62/readlink_call.py` once per sample and scheme, verifies the package against its pinned checksum list and preserves the caller's TSV. Leave program, weights, database and original outputs unchanged.

## Select the input

- Use a known scheme and a sample ID. For a directory of reads, pair mates by their shared sample key, flag missing or duplicate mates and preserve the user's sample names. Ask for missing scheme or pairing information only when the files and project records cannot establish it. Do not choose a scheme from the order of database folders.
- Accept a paired FASTQ (R1 then R2) or a coordinate-sorted indexed BAM aligned to the matching reference. Confirm BAM origin from alignment records or recorded FASTA checksum. Header bounds and index presence alone cannot prove sequence identity. For uncertain provenance, use the matching reads if available or ask for the reference record.
- Use one of the registered schemes. Map plain E. coli to the project's default Achtman seven-locus scheme unless the user or file provenance specifies Pasteur. Always state the scheme. Keep their ST identifiers separate even though the reference FASTA hash is shared.

| Alias | Scheme directory | Training |
|---|---|---|
| ecoli | Escherichia_coli_achtman | trained |
| kpn | Klebsiella_pneumoniae | trained |
| efae | Enterococcus_faecium | trained |
| sau | Staphylococcus_aureus | trained |
| ecoli8 | Escherichia_coli | unvalidated |
| kox | Klebsiella_oxytoca | unvalidated |
| pae | Pseudomonas_aeruginosa | unvalidated |
| sen | Salmonella_enterica | unvalidated |
| sep | Staphylococcus_epidermidis | unvalidated |
| smit | Streptococcus_mitis | unvalidated |

## Locate the runtime

Use Linux with Python, NumPy, SciPy, pysam and threadpoolctl as recorded in the release's `requirements.txt`. Paired reads also require BWA and SAMtools. Use the same Python interpreter for the helper and caller. Run on the host containing the data. Keep sample identifiers, absolute paths and run logs private.

On the project's fat04 host use the defaults below. Elsewhere set `HAPMLST_HOME` and `HAPMLST_DB_ROOT` or pass `--release` and `--db-root`. The release path must contain VERSION, SHA256SUMS and B62. Pass the database parent containing the scheme directories. The build archive under db/Strain and the legacy b62.py CLI serve other purposes.

```bash
R=/datapool/bioinfo/lijr/project/20190514_MLST/result2612
export HAPMLST_HOME="$R/17_hapMLST_final_2093e753_20261225/hapMLST_2093e753"
export HAPMLST_DB_ROOT="$R/02_reference_DB/hapMLST_DB"
```

Set `SKILL` to the directory containing this SKILL.md. On fat04 use `SKILL="$R/skills/hapmlst"`. Replace the input and output variables below with actual paths. Use a fresh output directory for each execution. Prefer `auto` and its frozen weights. Use `--mode fixed` or `--mode linked` only for an explicit branch comparison. Do not pass historical scope, weighted or training options.

## Run the requested task

Choose one invocation. Use `--check` in place of `--out-dir DIR` for an input check alone. Execution repeats validation automatically. For a setup audit use `--verify-release` alone to check the distribution without reads or runtime dependencies.

```bash
RUN="$SKILL/scripts/run_hapmlst.py"
python3 "$RUN" --sample "$ID" --species ecoli --fastq "$R1" "$R2" --out-dir "$NEW_DIR"
python3 "$RUN" --sample "$ID" --species kpn --bam "$BAM" --out-dir "$NEW_DIR"
python3 "$RUN" --manifest "$SHEET" --check
python3 "$RUN" --manifest "$SHEET" --out-dir "$NEW_DIR"
```

For batches, write a UTF-8 tab-separated manifest. Use exactly these five columns. Leave unused fields empty, including both trailing tabs for BAM. Paths are relative to the manifest or absolute. Use each sample and canonical scheme pair once. The wrapper processes rows sequentially. `--threads` controls BWA threads per pair (default 3).

```tsv
sample	species	bam	r1	r2
S01	ecoli		reads/S01_R1.fq.gz	reads/S01_R2.fq.gz
S02	kpn	align/S02.bam		
```

Read the JSON on stdout and check the exit code. Exit 0 indicates processing completed, including any biological no-calls. Exit 1 indicates at least one row failed. Inspect the per-row errors and logs, keep the full denominator and retry corrected rows in a new directory. Exit 2 indicates setup, manifest or usage errors. An interrupted run without a complete summary and run record is incomplete. Never overwrite a prior run.

## Report and audit

1. Read `summary.tsv` for one row per sample and scheme, `run.json` for version, paths and arguments, and numbered TSVs and logs for evidence. For existing outputs read the supplied files directly. Keep unknown version or reference information explicit.
2. Report counts by scheme and status, including failed rows. For `estimated`, pair `resolved_ST` with `resolved_relative_abundance` in order. The helper joins each list with commas. Quote abundance within selected STs of that scheme only. Preserve `unvalidated_scheme` even for high confidence.
3. Keep `ambiguous`, `partial`, `no_coverage` and `no_call` separate. Leave resolved values unavailable. Inspect raw `confidence_reason`, `tie_source`, `equivalent_STs`, breadth and depth before explaining uncertainty. Label raw STs as candidates. A missing result cannot establish biological absence. Treat `failed` as a technical error.
4. Report actual `ranking_mode` and `gate_reason` for auto runs, sample confidence and the output location. Distinguish the uncalibrated ranking score `prob` from abundance. Avoid inferring strain identity, transmission, infection, gene carriage or clinical management from an ST match.
