#!/usr/bin/env python3
"""
remove_ngap.py

Remove N-gaps and matching quality positions from JTax joined FASTQ files.
Output files are named {sample}.clean.fastq.

Example:
    python remove_ngap.py \
        -i /path/to/joined_reads \
        -o /path/to/jtax_joined_ngap_removed
"""
import argparse
import sys
from pathlib import Path

N_GAP = "N" * 8


def clean_fastq(in_path: Path, out_path: Path, ngap: str):
    """Remove the gap from sequence and quality in four-line FASTQ records."""
    gap_len = len(ngap)

    with open(in_path) as fin, open(out_path, "w") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            plus = fin.readline()
            qual = fin.readline().rstrip("\n")

            idx = seq.find(ngap)

            if idx == -1:
                # No configured N-gap was found; keep the read unchanged.
                fout.write(header)
                fout.write(seq + "\n")
                fout.write(plus)
                fout.write(qual + "\n")
            else:
                new_seq = seq[:idx] + seq[idx + gap_len:]
                new_qual = qual[:idx] + qual[idx + gap_len:]
                fout.write(header)
                fout.write(new_seq + "\n")
                fout.write(plus)
                fout.write(new_qual + "\n")


def derive_sample_name(f: Path, input_dir: Path) -> str:
    """
    Use the filename for a flat directory, or the parent directory name
    for sample-specific subdirectories.
    """
    if f.parent.resolve() == input_dir.resolve():
        name = f.name
        for suf in (".dj.fq", ".io.fq"):
            if name.endswith(suf):
                return name[: -len(suf)]
        return f.stem
    return f.parent.name


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-i", "--input-dir", required=True,
                     help="Directory containing joined FASTQ files; subdirectories are searched")
    ap.add_argument("-o", "--output-dir", required=True,
                     help="Directory for FASTQ files after N-gap removal")
    args = ap.parse_args()

    input_dir = Path(args.input_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    joined_files = sorted(list(input_dir.rglob("*.dj.fq")) + list(input_dir.rglob("*.io.fq")))
    if not joined_files:
        sys.exit(f"[ERROR] {input_dir} contains no *.dj.fq or *.io.fq files.")

    seen_names = set()

    for f in joined_files:
        sample_name = derive_sample_name(f, input_dir)

        if sample_name in seen_names:
            sys.exit(f"[ERROR] Duplicate sample name: '{sample_name}' was already processed. "
                      f"(file: {f}); check directory structure.")
        seen_names.add(sample_name)

        out_path = output_dir / f"{sample_name}.clean.fastq"

        clean_fastq(f, out_path, N_GAP)


if __name__ == "__main__":
    main()
