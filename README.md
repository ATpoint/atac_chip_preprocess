# atac_chip_preprocess

![CI](https://github.com/ATpoint/atac_chip_preprocess/actions/workflows/CI.yml/badge.svg)
[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A526.04.0-23aa62.svg)](https://www.nextflow.io/)

Nextflow pipeline for ATAC-seq, ChIP-seq and similar assays: from fastq files to filtered alignments, peaks, bigwigs and quality control.

![Flowchart](docs/flowchart.svg)

## Usage

Requires Nextflow >= 26.04.0 and one of the profiles `docker`, `singularity`, `apptainer`, `podman` or `conda`.

**1. Create the index** (once per genome)

```bash
mkdir idx && bowtie2-build genome.fa idx/genome
```

**2. Run the pipeline**

```bash
# ATAC-seq
nextflow run ATpoint/atac_chip_preprocess -r main -profile singularity \
    --samplesheet samplesheet.csv --index path/to/idx --species mm

# ChIP-seq and others
nextflow run ATpoint/atac_chip_preprocess -r main -profile singularity \
    --samplesheet samplesheet.csv --index path/to/idx --species mm --atacseq false
```

The samplesheet has one row per fastq file or pair. Rows with the same sample name are merged, and `r2` is empty for single-end data.

```
sample,r1,r2
sampleA,/path/A_lane1_R1.fq.gz,/path/A_lane1_R2.fq.gz
sampleA,/path/A_lane2_R1.fq.gz,/path/A_lane2_R2.fq.gz
sampleB,/path/B.fq.gz,
```

## Options

| Option | Description |
|---|---|
| `--outdir` | output folder, default `atac_chip_preprocess_results` |
| `--species` | `mm` or `hs`, for the genome size and the blacklist (mm10 or hg38) |
| `--blacklist` | BED file to use instead of the default blacklist |
| `--filter_blacklist false` | do not filter peaks against a blacklist |
| `--chr_regex` | chromosomes to keep, default `'^chr([0-9]+\|X\|Y)$'`, so no chrM and no random contigs |
| `--min_mapq`, `--flag_remove` | alignment filters, default `20` and `3332` (unmapped, not primary, duplicate, supplementary) |
| `--fragment_length` | for single-end data, not for ATAC-seq, default `250` |
| `--macs_additional='...'` | options for `macs2`, replaces the default. The `=` is necessary. |
| `--do_not_trim` | skip trimming |
| `--keep_merge`, `--keep_trim` | keep merged or trimmed fastq files |

Use `--help` for all options, including those for `fastp`, `bowtie2`, `sambamba` and `samtools`.

## Slurm

Add the profile `slurm` to submit every step as a job. It uses the queue `normal` with a time limit of 8h:

```bash
nextflow run ATpoint/atac_chip_preprocess -r main -profile singularity,slurm \
    --samplesheet samplesheet.csv --index path/to/idx --species mm \
    -bg > pipeline.log
```

For other settings, leave out the profile `slurm` and provide a config file with `-profile singularity -c slurm.config`:

```groovy
process {
    executor = 'slurm'
    queue    = 'long'
    time     = '24h'

    // default for the alignment is 16 CPUs and 16GB
    withLabel: 'process_align' {
        cpus   = 32
        memory = 32.GB
    }
}
```

## Output

See the [example output](misc/README.md) for what the reports look like.

| Folder | Content |
|---|---|
| `alignments_filtered` | filtered alignments, duplicates removed |
| `alignments_unfiltered` | all alignments, duplicates marked |
| `peaks` | peaks (`narrowPeak`) and their summits (`bed`). Samples without peaks are listed in `no_peaks.txt`. |
| `bed_files` | transposase cutsites, only for ATAC-seq |
| `bigwig` | coverage tracks, not normalized |
| `frips` | fraction of reads in peaks for samples with peaks |
| `multiqc`, `fastqc`, `fastq_trimmed` | quality control |
| `misc` | chromosome sizes, insert sizes for paired-end data |
| `pipeline_info` | software versions and the command line of every task |

For ATAC-seq, peaks, FRiPs and bigwigs are based on the cutsites, which are the 5' ends of the reads shifted by +4/-5bp. For other assays they are based on the fragments.

See also: [changelog](CHANGELOG.md), [citations](CITATIONS.md), [blacklists](assets/BLACKLISTS.md), [license](LICENSE) (MIT)

For Nextflow versions before 26.04 use `-r v2.3`.
