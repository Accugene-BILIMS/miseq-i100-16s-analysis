# JTax-based 16S analysis

Run the workflow in this order: fastp trimming, FASTQ decompression, JTax joining, N-gap removal, and QIIME 2 analysis. The scripts are in `Jtax_based_code`.

fastp writes compressed FASTQ files. Decompress them before running `run_join_only.py`, which reads uncompressed FASTQ files:

```bash
gzip -dk /path/to/fastp_trimmed/*.fastq.gz
```

Pass the same `fastp_trimmed` directory to `run_join_only.py -i`. The `-k` flag keeps the compressed files. See [QIIME 2 follow-up analysis](Jtax_based_code/QIIME2_follow_analysis/README.md) for the final input manifest and classifier.
