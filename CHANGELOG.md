# atac_chip_preprocess

# v3.0

Parameter names and output folders did not change. Cutsites, peaks, bigwigs and alignments are the same as before, except for the fixes below.

**Fixes that can change results**
- The default of `--chr_regex` kept random contigs such as `chr1_GL456210_random`, although documented otherwise. They are now removed.
Use `--chr_regex 'chr[1-9,X,Y]'` for the old behavior. The value is now an extended regular expression (`grep -E`).
- With a custom `--chr_regex` that matches thousands of contigs, the filtered BAM file silently lost most of the reads.
- `--blacklist` was ignored and the default blacklist was used instead.
- The summits (`*_peaks.bed`) could contain summits of peaks that had been removed by the blacklist.
- FRiPs of single-end data other than ATAC-seq: reads were extended by `--fragment_length` and not to it.
- FRiPs of ATAC-seq are now based on the shifted cutsites, as the peaks and bigwigs, and no longer on the unshifted 5' ends.

**Fixes of errors**
- `--filter_blacklist false` stopped the pipeline
- an index with a dot in its name, such as `GRCm38.p6`, stopped the alignment. Large indexes (`bt2l`) are now supported.
- missing fastq files, and samples that mix single- and paired-end data, are now detected before the first process starts
- fastq files with identical names in different folders are now supported. FastQC results are therefore named by sample.
- the message at the end of the run now tells whether the pipeline completed or failed
- files are no longer owned by root when using docker

**Changes**
- requires Nextflow >= 26.04.0
- validation of parameters and samplesheet with `nf-schema`, which replaces the custom code. New `--help` option.
Sample names must not be plain numbers and must only contain letters, digits and `. _ + -`.
- software versions are collected with topic channels, and are in `pipeline_info/software_versions.yml` (was `software_versions.txt`)
- the command lines of all tasks are now in the Nextflow report `pipeline_info/execution_report.html` (was `command_lines.txt`)
- FRiPs are now part of the MultiQC report (as featureCounts)
- resources and publishing moved to `configs/`, new profiles `podman` and `conda`
- new container based on micromamba with pinned versions, built, tested and pushed by a GitHub action
- tests with `nf-test`, CI commits example output to `misc/`
- removed `--min_nf_version`, the minimum version is in the manifest
- added MIT license

# v2.3
- last version for Nextflow < 26.04
- fix path to the hg38 blacklist for ATAC-seq
- add resources for the bigwig process

# v2.2
- trim process will now always output fastp report regardless of `--keep_trim`
- improve documentation

# v2.1
- input is now a samplesheet indicating sample name and the R1/R2 files plus a group information.
- separated trimming and alignment/sort into separate processes
- allow multiple fastq files per sample, will be merged prior to alignment by a dedicated process
- called peaks are now filtered against provided blacklists, currently mm10 and hg38 are supported
- now publish software versions and command lines (the latter separated by process and sample) into a dedicated pipeline directory
- major code cleanup
- new container versions
- better documentation

## 2.0
- added error strategy `finish` to all modules
- all modules use the same publishing mode which by default is `copy`
- some eye-candy in the startup message
- only run with <= 21.04.3 as in later versions include statements must be outside the workflow definitions, which we have not yet done
- remove the conda CI test, only run with Docker

## < 2.0
(...)
