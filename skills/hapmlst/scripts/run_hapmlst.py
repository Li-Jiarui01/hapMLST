#!/usr/bin/env python3
"""Run the frozen RC2 Open caller once per sample/scheme, preserving its TSVs."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

TAG = "readlink-rc2-open-20261223"
VERSION = "2093e753c259ce9497277205e675fe68332975f6"
LOCK = "1c23f4124b96f8b0bee559bdae5d42c367bbb5021c42352073df85e7fed3780b"
PACKAGE = "hapMLST_2093e753"
ALIASES = dict(ecoli8="Escherichia_coli", kox="Klebsiella_oxytoca",
               pae="Pseudomonas_aeruginosa", sen="Salmonella_enterica",
               sep="Staphylococcus_epidermidis", smit="Streptococcus_mitis")
FIELDS = "sample species bam r1 r2".split()
SUMMARY = ("row sample scheme status sample_confidence transfer ranking_mode "
           "gate_reason breadth mean_depth reference_id resolved_ST "
           "resolved_relative_abundance raw_tsv error").split()


def require(test, message):
    if not test:
        raise ValueError(message)


def verify(path, expected):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1048576), b""):
            h.update(part)
    require(h.hexdigest() == expected, "SHA256 mismatch: " + str(path))


def read_tsv(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", strict=True)
        rows = list(reader)
        require(rows and all(None not in r and None not in r.values() for r in rows),
                "Empty or ragged TSV: " + str(path))
        return reader.fieldnames, rows


def release(path):
    verify(path / "SHA256SUMS", LOCK)
    for line in (path / "SHA256SUMS").read_text().splitlines():
        sha, name = line.split(None, 1)
        verify(path / name, sha)
    require((path / "VERSION").read_text().splitlines() == [TAG, VERSION],
            "Incorrect hapMLST release")
    refs = {r["scheme_directory"]: r for r in read_tsv(path / "database_manifest.tsv")[1]}
    aliases = {s.lower(): s for s in refs}
    aliases.update({r["registry_key"].lower(): s for s, r in refs.items()})
    aliases.update(ALIASES)
    aliases.update({alt: ALIASES[k] for alt, k in zip(
        ("paer", "salmonella", "sepid", "mitis"), ("pae", "sen", "sep", "smit"))})
    return refs, aliases


def options():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--release", type=Path, default=os.getenv("HAPMLST_HOME"))
    p.add_argument("--db-root", type=Path, default=os.getenv("HAPMLST_DB_ROOT"))
    p.add_argument("--manifest", type=Path, help="TSV: sample species bam r1 r2")
    p.add_argument("--sample")
    p.add_argument("--species")
    group = p.add_mutually_exclusive_group()
    group.add_argument("--bam")
    group.add_argument("--fastq", nargs=2, metavar=("R1", "R2"))
    p.add_argument("--threads", type=int, default=3, help="BWA threads per pair")
    p.add_argument("--mode", choices=["auto", "linked", "fixed"], default="auto")
    p.add_argument("--out-dir", type=Path, help="New directory, required for execution")
    p.add_argument("--check", action="store_true", help="Preflight only, no output files")
    p.add_argument("--verify-release", action="store_true", help="Check package only")
    a = p.parse_args()
    if a.release is None:
        local = Path.cwd()
        a.release = next((d for d in (local, local / PACKAGE)
                          if (d / "B62/readlink_call.py").is_file()), None)
        if a.release is None:
            p.error("Set HAPMLST_HOME or pass --release to locate the hapMLST release")
    a.release = a.release.resolve()
    if a.db_root is not None:
        a.db_root = a.db_root.resolve()
    elif not a.verify_release:
        p.error("Set HAPMLST_DB_ROOT or pass --db-root to locate the scheme database")
    single = any(x is not None for x in (a.sample, a.species, a.bam, a.fastq))
    if a.verify_release:
        if single or a.manifest or a.check or a.out_dir:
            p.error("--verify-release must be used without sample or output options")
        return a
    if a.threads < 1 or (not a.check and not a.out_dir):
        p.error("Use positive --threads and supply --out-dir for execution")
    if a.manifest and single:
        p.error("Use either --manifest or individual sample flags")
    if not a.manifest and not (a.sample and a.species and (a.bam or a.fastq)):
        p.error("Specify --manifest or --sample --species and one input source")
    return a


def jobs(a, aliases):
    if a.manifest:
        header, rows = read_tsv(a.manifest)
        require(header == FIELDS, "Expected TSV columns in order: " + " ".join(FIELDS))
        base = a.manifest.resolve().parent
    else:
        rows = [dict(zip(FIELDS, [a.sample, a.species, a.bam or ""] + (a.fastq or ["", ""])))]
        base = Path.cwd()
    seen = set()
    for i, r in enumerate(rows, 1):
        sample = r["sample"]
        require(sample.strip() == sample and sample and sample.isprintable(),
                "Invalid sample ID on row %d" % i)
        scheme = aliases.get(r["species"].lower())
        require(scheme, "Unknown scheme on row %d: %s" % (i, r["species"]))
        require((sample, scheme) not in seen, "Duplicate sample/scheme on row %d" % i)
        seen.add((sample, scheme))
        require([bool(r[k]) for k in FIELDS[2:]] in ([True, False, False], [False, True, True]),
                "Expected BAM alone or both mates on row %d" % i)
        files = [str((base / r[k]).absolute()) for k in FIELDS[2:] if r[k]]
        yield dict(row=i, sample=sample, scheme=scheme, files=files)


def preflight(job, root, ref, cache):
    scheme, files = job["scheme"], job["files"]
    directory = root / scheme
    paired = len(files) == 2
    if (scheme, paired) not in cache:
        for name, key in [("all_ST.pos", "positions"), ("gene_directions.tsv", "directions")]:
            verify(directory / name, ref[key + "_sha256"])
        fasta = directory / "ref.fna"
        if paired or fasta.is_file():
            verify(fasta, ref["reference_sha256"])
        if paired:
            for suffix in ("amb", "ann", "bwt", "pac", "sa"):
                require((directory / ("ref.fna." + suffix)).stat().st_size, "Empty BWA index")
            for exe in ("bwa", "samtools"):
                require(shutil.which(exe), "Missing executable: " + exe)
        cache.add((scheme, paired))
    for path in files:
        require(Path(path).is_file() and os.access(path, os.R_OK) and Path(path).stat().st_size,
                "Missing, empty or unreadable input: " + path)
    job["expected_reference_sha256"] = ref["reference_sha256"]
    if paired:
        require(not os.path.samefile(*files), "R1 and R2 refer to the same file")
        job["reference_check"] = "database_fasta_and_layout"
    else:
        import pysam
        with pysam.AlignmentFile(files[0], "rb", require_index=True) as bam:
            order = bam.header.to_dict().get("HD", {}).get("SO")
            require(order in ("coordinate", None, "unknown"), "BAM is not coordinate-sorted")
            contigs = dict(zip(bam.references, bam.lengths))
            with (directory / "all_ST.pos").open() as positions:
                for line in positions:
                    if line.strip():
                        chrom, pos = line.split()[:2]
                        require(int(pos) <= contigs.get(chrom, 0), "BAM target mismatch: " + chrom)
        job["reference_check"] = "layout_and_header_only_verify_BAM_provenance"
        job["bam_sort_header"] = order or "unspecified"


def summarize(job, path, mode, ref):
    rows = read_tsv(path)[1]
    keys = "sample scheme status sample_confidence transfer reference_id".split()
    first = rows[0]
    require(all(all(r[k] == first[k] for k in keys) and r["requested_mode"] == mode
                for r in rows), "Inconsistent caller output")
    require(all(first[k] == job[k] for k in ("sample", "scheme")), "Unexpected sample or scheme")
    expected = "trained_scheme" if ref["training_scheme"] == "True" else "unvalidated_scheme"
    require(first["transfer"] == expected, "Unexpected transfer flag")
    status = first["status"]
    require(status in ("estimated", "ambiguous", "partial", "no_coverage", "no_call"),
            "Unexpected status: " + status)
    result = {k: first[k] for k in keys + ["breadth", "mean_depth"]}
    result["ranking_mode"] = first.get("ranking_mode", mode)
    result["gate_reason"] = first.get("gate_reason", "NA")
    if status == "estimated":
        values = [float(r["resolved_relative_abundance"]) for r in rows]
        require(all(r["resolved_ST"] not in ("", "NA") for r in rows)
                and all(0 <= x <= 1 for x in values)
                and math.isclose(sum(values), 1.0, abs_tol=1e-5), "Invalid resolved calls")
    else:
        require(all(r["resolved_ST"] == r["resolved_relative_abundance"] == "NA"
                    for r in rows), "Unexpected resolved call")
    for k in ("resolved_ST", "resolved_relative_abundance"):
        result[k] = ",".join(r[k] for r in rows) if status == "estimated" else "NA"
    return result


def main():
    a = options()
    refs, aliases = release(a.release)
    report = dict(release=str(a.release), version=VERSION, tag=TAG, schemes=len(refs))
    if a.verify_release:
        print(json.dumps(report))
        return 0
    items = list(jobs(a, aliases))
    caller = [sys.executable, "-B", str(a.release / "B62/readlink_call.py")]
    probe = subprocess.run(caller + ["--help"], stdout=subprocess.DEVNULL)
    require(probe.returncode == 0, "Caller cannot start. Check the Python environment.")
    out = None if a.check else a.out_dir.absolute()
    if out:
        require(a.release not in out.resolve().parents and a.db_root not in out.resolve().parents,
                "Use an output directory outside the release and database")
        out.mkdir(parents=True, exist_ok=False)
    cache, table = set(), []
    for job in items:
        row = {k: job[k] for k in ("row", "sample", "scheme")}
        ref = refs[job["scheme"]]
        try:
            preflight(job, a.db_root, ref, cache)
            if not out:
                row["status"] = "ready"
            else:
                stem = "%06d" % job["row"]
                path, log = out / (stem + ".tsv"), out / (stem + ".log")
                args = caller + ["--species", job["scheme"], "--sample=" + job["sample"],
                                 "--db-root", str(a.db_root), "--mode", a.mode,
                                 "--threads", str(a.threads), "--out", str(path)]
                args += ["--bam" if len(job["files"]) == 1 else "--fastq"] + job["files"]
                job["argv"] = args
                with log.open("xb") as f:
                    job["exit_code"] = subprocess.run(args, stdout=f, stderr=f).returncode
                require(job["exit_code"] == 0, "Caller failed. See " + log.name)
                row["raw_tsv"] = path.name
                row.update(summarize(job, path, a.mode, ref))
        except (OSError, ValueError, KeyError, csv.Error, ImportError, RuntimeError) as exc:
            row.update(status="failed", error=str(exc))
        table.append(row)
        job.update(row)
    failed = sum(r["status"] == "failed" for r in table)
    report.update(db_root=str(a.db_root), mode=a.mode, count=len(items), failed=failed,
                  check_only=a.check, out_dir=str(out) if out else None)
    if out:
        with (out / "summary.tsv").open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, SUMMARY, delimiter="\t", lineterminator="\n", restval="NA")
            writer.writeheader()
            writer.writerows(table)
        with (out / "run.json").open("x", encoding="utf-8") as f:
            json.dump(dict(report, jobs=items), f, indent=2)
    else:
        report["jobs"] = items
    print(json.dumps(report))
    return 1 if failed else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, KeyError, csv.Error) as exc:
        print(json.dumps({"error": str(exc)}), file=sys.stderr)
        sys.exit(2)
