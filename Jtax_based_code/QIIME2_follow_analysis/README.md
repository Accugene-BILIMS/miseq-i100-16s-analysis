# QIIME 2 follow-up analysis

`run_qiime2_follow_analysis.sh` imports single-end FASTQ files after JTax joining and N/gap removal, summarizes the imported data, runs DADA2 `denoise-single`, and classifies representative sequences.

The input manifest uses the `SingleEndFastqManifestPhred33V2` format. Its `absolute-filepath` column must point to the single-end FASTQ files produced **after JTax joining and subsequent N/gap removal** (`*.clean.fastq` from `remove_ngap.py`). Do not use the original paired-end FASTQ files or the intermediate JTax joined files as manifest input. See [`manifest.example.tsv`](manifest.example.tsv) for the two required columns. Replace the example sample IDs and paths with the IDs and **absolute paths** of your own processed FASTQ files. The example paths do not point to real files.

The taxonomy classifier used for this analysis was the Greengenes2 **2022.10 backbone full-length naive Bayes classifier**. Supply the location of that `.qza` artifact as the third argument. The classifier itself and the server-specific path are not included here.

```bash
bash run_qiime2_follow_analysis.sh V1V5 manifest.tsv /path/to/greengenes2-classifier.qza results/V1V5
```

Supported regions and DADA2 truncation lengths: V3V4 = 425, V1V5 = 840, V1V6 = 882, V1V9 = 734. Other QIIME 2 parameters use the installed version's defaults.
