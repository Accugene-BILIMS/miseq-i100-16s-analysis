#!/usr/bin/env python3
"""
run_join_only.py

Run JTax joining on uncompressed, primer-trimmed paired FASTQ files.
Uses direct joining (dj), an eight-base N gap, and no primer trimming.

Example:
    python run_join_only.py \
        -i /path/to/fastp_trimmed_uncompressed \
        -o /path/to/joined_reads \
        --primer /path/to/primer.fa \
        --l1 480 --l2 254
"""
import argparse
import subprocess
import sys
from pathlib import Path


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Run JoinPairedRead.pl without reference building or classification")
    p.add_argument("-i", "--input-dir", required=True,
                    help="Directory containing uncompressed R1/R2 .fastq or .fq files")
    p.add_argument("-o", "--output-dir", required=True,
                    help="Directory for joined reads (*.dj.fq)")
    p.add_argument("--primer", required=True,
                    help="Primer FASTA path required by JoinPairedRead.pl")
    p.add_argument("--l1", type=int, required=True, help="Forward read length (-l1)")
    p.add_argument("--l2", type=int, required=True, help="Reverse read length (-l2)")
    return p


def find_pairs(input_dir: Path):
    pairs = []
    candidates = sorted(list(input_dir.glob("*_R1*.fastq")) + list(input_dir.glob("*_R1*.fq")))
    for r1 in candidates:
        r2_name = r1.name.replace("_R1", "_R2")
        r2 = input_dir / r2_name
        sample_name = r1.name.split("_R1")[0]
        if r2.exists():
            pairs.append((sample_name, r1, r2))
        else:
            sys.exit(f"[ERROR] Missing R2 for {r1.name}: expected {r2}")
    return pairs


def main():
    args = build_parser().parse_args()
    input_dir = Path(args.input_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    primer_fa = str(Path(args.primer).resolve())
    if not Path(primer_fa).exists():
        sys.exit(f"[ERROR] Primer file not found: {primer_fa}")

    pairs = find_pairs(input_dir)
    if not pairs:
        sys.exit(f"[ERROR] {input_dir} : no R1/R2 pairs found.")

    n_fail = 0

    for sample_name, r1, r2 in pairs:
        out_fq = output_dir / f"{sample_name}.dj.fq"

        if out_fq.exists() and out_fq.stat().st_size > 0:
            continue

        cmd = [
            "JoinPairedRead.pl",
            "-l1", str(args.l1), "-l2", str(args.l2),
            "-trimp", "0",
            "-nl", "8",
            "-join", "dj",
            "-out", str(out_fq.with_suffix("")),  # JoinPairedRead.pl appends ".fq".
            "-cpu", "1",
            str(r1), str(r2), primer_fa,
        ]

        log_path = output_dir / f"{sample_name}.log"
        with open(log_path, "w") as logf:
            result = subprocess.run(cmd, cwd=str(output_dir), stdout=logf, stderr=subprocess.STDOUT)

        if result.returncode != 0 or not out_fq.exists() or out_fq.stat().st_size == 0:
            print(f"[FAIL] {sample_name}: check log {log_path}", file=sys.stderr)
            n_fail += 1

    if n_fail > 0:
        sys.exit(f"[ERROR] Joining failed for {n_fail} sample(s).")


if __name__ == "__main__":
    main()
