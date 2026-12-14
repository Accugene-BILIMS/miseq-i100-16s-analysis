# MiSeq i100 Plus 16S rRNA Gene Analysis

Analysis scripts and sample metadata for a study evaluating how 16S rRNA gene target regions and paired-end read processing influence microbiome profiling using Illumina MiSeq i100 Plus sequencing data. The study compares V3–V4, V1–V5, V1–V6, and V1–V9 regions and includes fecal, oral, skin, vaginal, soil, mock community, and control samples.

The workflow currently provided in this repository uses fastp for primer and read length trimming, JTax for direct joining, N-gap removal, and QIIME 2 for denoising and taxonomic classification.

![16S rRNA analysis workflow using fastp, JTax direct joining, N-gap removal, and QIIME 2](Images/jtax_pipeline.png)

## Repository contents

| File or directory | Purpose |
| --- | --- |
| `Jtax_based_code/Fastp_trimming/run_fastp_trim.py` | Trim paired reads with fastp |
| `Jtax_based_code/Jtax_joining/run_join_only.py` | Join paired reads with JTax `JoinPairedRead.pl` |
| `Jtax_based_code/Ngap_remove/remove_ngap.py` | Remove the joining N-gap and corresponding quality characters |
| `Jtax_based_code/QIIME2_follow_analysis/` | QIIME 2 commands, input manifest example, and classifier information |
| `Metadata/metadata_233samples.csv` | Sample IDs, experimental conditions, and follow-up analysis inclusion |

## Requirements

Install Python 3, fastp, JTax, and QIIME 2 with the `demux`, `dada2`, and `feature-classifier` plugins. The commands `fastp`, `JoinPairedRead.pl`, and `qiime` must be available in the environments used for their respective steps. FASTQ decompression requires `gzip`.

Taxonomic classification uses the Greengenes2 **2022.10 backbone full-length naive Bayes classifier**. Provide a compatible classifier artifact locally when running the QIIME 2 step.

JTax source is available at [TLlab/JTax](https://github.com/TLlab/JTax). The server installation is based on commit `35250bd27f512ca596d0b3fd8f99a6f799eb1959`.

## Region-specific parameters

The fastp wrapper interprets `--trunc-f` and `--trunc-r` in original-read coordinates. After primer trimming, maximum read lengths are calculated as `trunc_f - primer_f` and `trunc_r - primer_r`. Use these lengths for the joining wrapper's `--l1` and `--l2` arguments.

| Region | `--primer-f` | `--primer-r` | `--trunc-f` | `--trunc-r` | Joining `--l1` | Joining `--l2` | DADA2 `trunc_len` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| V3–V4 | 17 | 21 | 300 | 165 | 283 | 144 | 425 |
| V1–V5 | 20 | 20 | 500 | 381 | 480 | 361 | 840 |
| V1–V6 | 20 | 19 | 500 | 422 | 480 | 403 | 882 |
| V1–V9 | 20 | 16 | 500 | 270 | 480 | 254 | 734 |

The fastp mean quality threshold is fixed at 20. The joining wrapper uses direct joining (`dj`), an eight-base N-gap, no additional primer trimming (`trimp=0`), and one CPU.

## Run the workflow

Run the following commands from the repository root, using paths to your own inputs and outputs. This example uses the V1–V5 settings. Process each region separately with the corresponding parameters above.

### 1. Trim paired reads

Place matching R1 and R2 files in forward and reverse directories, respectively.

```bash
python Jtax_based_code/Fastp_trimming/run_fastp_trim.py \
  -i /path/to/forward /path/to/reverse \
  -o /path/to/fastp_trimmed \
  --primer-f 20 --primer-r 20 \
  --trunc-f 500 --trunc-r 381
```

### 2. Decompress trimmed reads

Keep the compressed files and create uncompressed FASTQ files for joining.

```bash
gzip -dk /path/to/fastp_trimmed/*.fastq.gz
```

### 3. Join paired reads

Supply the region's primer FASTA file, which is a required argument to `JoinPairedRead.pl`. Primer trimming has already been performed by fastp.

```bash
python Jtax_based_code/Jtax_joining/run_join_only.py \
  -i /path/to/fastp_trimmed \
  -o /path/to/joined_reads \
  --primer /path/to/primer.fa \
  --l1 480 --l2 361
```

### 4. Remove the N-gap

```bash
python Jtax_based_code/Ngap_remove/remove_ngap.py \
  -i /path/to/joined_reads \
  -o /path/to/jtax_joined_ngap_removed
```

### 5. Run QIIME 2

Prepare a `SingleEndFastqManifestPhred33V2` manifest using sample IDs and absolute paths to the `*.clean.fastq` files produced by N-gap removal. Use a separate manifest for each region.

```bash
bash Jtax_based_code/QIIME2_follow_analysis/run_qiime2_follow_analysis.sh \
  V1V5 /path/to/manifest.tsv \
  /path/to/greengenes2-classifier.qza /path/to/results/V1V5
```

This step imports the reads, runs `demux summarize`, performs DADA2 `denoise-single`, and assigns taxonomy using `classify-sklearn`. Supported region arguments are `V3V4`, `V1V5`, `V1V6`, and `V1V9`.

See the [QIIME 2 instructions](Jtax_based_code/QIIME2_follow_analysis/README.md) and [example manifest](Jtax_based_code/QIIME2_follow_analysis/manifest.example.tsv) for input details.

## Sample metadata

`Metadata/metadata_233samples.csv` describes 233 sequencing libraries. Multiple libraries can originate from the same biological sample and represent different target regions or experimental conditions. Of these libraries, 164 were included in the follow-up analysis and 69 were excluded, as indicated by `yes` and `no` in the `used_in_followup_analysis` column.

| Column | Description |
| --- | --- |
| `sample_id` | Research sample/library ID used to identify the sequencing input |
| `Biological_sample` | Source sample label extracted from sample_id (e.g., Gut1, Vagin1, Vaginal1, Mock-A, PC, NC), preserving the original spelling |
| `sample_type` | Gut, Oral, Skin, Vaginal, Soil, Mock, or Control |
| `target_region` | V3–V4, V1–V5, V1–V6, or V1–V9 |
| `polymerase` | KAPA or NEB |
| `index_type` | Nextera or UD |
| `control_type` | Positive or Negative for control libraries |
| `mock_community` | Mock community label A, C, H, or Q |
| `used_in_followup_analysis` | Whether the library was included in the follow-up analysis (164 libraries) |

Empty `control_type` and `mock_community` cells indicate that the field does not apply.
