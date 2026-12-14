#!/usr/bin/env python3
"""
run_fastp_trim.py

Trim paired reads in forward and reverse directories with fastp.
Primer trim lengths and read length cutoffs are supplied per region.
Mean quality threshold is fixed at 20.

Example:
  python run_fastp_trim.py \
      -i /path/to/forward /path/to/reverse \
      -o /path/to/fastp_trimmed \
      --primer-f 20 --primer-r 19 \
      --trunc-f 500 --trunc-r 422
"""
import argparse
import subprocess
import sys
from pathlib import Path

AVERAGE_QUAL = 20


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description="Trim paired reads from forward and reverse directories with fastp"
    )
    p.add_argument("-i", "--input", nargs=2, required=True,
                    metavar=("FORWARD_DIR", "REVERSE_DIR"),
                    help="Directories containing R1 and R2 FASTQ files")
    p.add_argument("-o", "--output", required=True,
                    metavar="OUTPUT_DIR",
                    help="Directory for trimmed FASTQ files")
    p.add_argument("--primer-f", type=int, required=True,
                    help="Number of bases to remove from the start of R1")
    p.add_argument("--primer-r", type=int, required=True,
                    help="Number of bases to remove from the start of R2")
    p.add_argument("--trunc-f", type=int, required=True,
                    help="R1 length cutoff in original-read coordinates")
    p.add_argument("--trunc-r", type=int, required=True,
                    help="R2 length cutoff in original-read coordinates")

    p.add_argument("--threads", type=int, default=4, help="fastp threads (default: 4)")
    return p


def run_one_sample(r1_in: str, r2_in: str, r1_out: str, r2_out: str,
                    primer_f: int, primer_r: int, trunc_f: int, trunc_r: int,
                    threads: int) -> bool:
    """Run fastp on one read pair; return True on success."""
    l1 = trunc_f - primer_f
    l2 = trunc_r - primer_r
    if l1 <= 0 or l2 <= 0:
        print(f"  [ERROR] Primer lengths must be smaller than truncation cutoffs (L1={l1}, L2={l2})", file=sys.stderr)
        return False

    out_dir = Path(r1_out).parent
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = Path(r1_out).name.rsplit(".", 2)[0]
    json_path = str(out_dir / f"{stem}.fastp.json")
    html_path = str(out_dir / f"{stem}.fastp.html")

    cmd = [
        "fastp",
        "-i", r1_in, "-I", r2_in,
        "-o", r1_out, "-O", r2_out,
        "--trim_front1", str(primer_f),
        "--trim_front2", str(primer_r),
        "--max_len1", str(l1),
        "--max_len2", str(l2),
        "--disable_adapter_trimming",
        "--average_qual", str(AVERAGE_QUAL),
        "--json", json_path,
        "--html", html_path,
        "--thread", str(threads),
    ]

    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  [FAIL] fastp failed (exit {result.returncode})", file=sys.stderr)
        print(result.stderr, file=sys.stderr)
        return False

    return True


def find_pairs(fwd_dir: Path, rev_dir: Path):
    """Match {sample}_R1*.fastq.gz to {sample}_R2*.fastq.gz.
    Return sorted (sample_name, r1_path, r2_path) tuples.
    """
    pairs = []
    r1_files = sorted(list(fwd_dir.glob("*_R1*.fastq.gz")) + list(fwd_dir.glob("*_R1*.fq.gz")))
    for r1 in r1_files:
        r2_name = r1.name.replace("_R1", "_R2")
        r2 = rev_dir / r2_name
        sample_name = r1.name.split("_R1")[0]
        if r2.exists():
            pairs.append((sample_name, r1, r2))
        else:
            sys.exit(f"[ERROR] Missing R2 for {r1.name}: expected {r2}")
    return pairs


def main():
    args = build_parser().parse_args()

    fwd_dir, rev_dir = (Path(path) for path in args.input)
    if not fwd_dir.is_dir() or not rev_dir.is_dir():
        sys.exit("[ERROR] -i requires forward and reverse directories.")

    out_dir = Path(args.output)
    out_dir.mkdir(parents=True, exist_ok=True)

    pairs = find_pairs(fwd_dir, rev_dir)
    if not pairs:
        sys.exit(f"[ERROR] No R1/R2 pairs found in {fwd_dir} and {rev_dir}.")

    n_fail = 0
    for sample_name, r1, r2 in pairs:
        r1_out = out_dir / f"{sample_name}_R1.trim.fastq.gz"
        r2_out = out_dir / f"{sample_name}_R2.trim.fastq.gz"
        ok = run_one_sample(
            str(r1), str(r2), str(r1_out), str(r2_out),
            args.primer_f, args.primer_r, args.trunc_f, args.trunc_r,
            args.threads,
        )
        n_fail += int(not ok)

    if n_fail > 0:
        sys.exit(f"[ERROR] fastp failed for {n_fail} sample(s).")


if __name__ == "__main__":
    main()
