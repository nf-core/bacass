# nf-core/bacass: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Quality trimming and QC](#quality-trimming-and-qc)
  - [Short Read Trimming](#short-read-trimming)
  - [Short Read RAW QC](#short-read-raw-qc)
  - [Long Read Trimming](#long-read-trimming)
  - [Long Read RAW QC](#long-read-raw-qc)
- [Taxonomic classification](#taxonomic-classification)
- [Assembly Output](#assembly-output)
  - [Polished assemblies](#polished-assemblies)
- [Assembly QC with QUAST and BUSCO](#assembly-qc-with-quast-and-busco)
- [Annotation](#annotation)
- [Report](#report)
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

## Quality trimming and QC

### Short Read Trimming

This step quality trims the end of reads, removes degenerate or too short reads and if needed,
combines reads coming from multiple sequencing runs.

<details markdown="1">
<summary>Output files</summary>

- `reads_qc/shortreads/fastp/trimmed_reads/`
  - `*.fastp.fastq.gz`: The trimmed/modified/unmerged fastq reads

</details>

### Short Read RAW QC

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

![MultiQC - FastQC sequence counts plot](images/mqc_fastqc_counts.png)

![MultiQC - FastQC mean quality scores plot](images/mqc_fastqc_quality.png)

![MultiQC - FastQC adapter content plot](images/mqc_fastqc_adapter.png)

> [!NOTE]
> The FastQC plots displayed in the MultiQC report shows _untrimmed_ reads. They may contain adapter sequence and potentially regions with low quality.

<details markdown="1">
<summary>Output files</summary>

- `reads_qc/shortreads/fastqc/raw/`
  - `*.html`: FastQC report containing quality metrics.
  - `*.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

![FastQC report](images/fastqc.png)

</details>

### Long Read Trimming

This step performs long read trimming on Nanopore input (if provided) using [PoreChop](https://github.com/rrwick/Porechop) or filtering using [Filtlong](https://github.com/rrwick/Filtlong). Optionally, long reads can be downsampled to a target genome coverage using [Rasusa](https://github.com/mbhall88/rasusa) prior to trimming.

<details markdown="1">
<summary>Output files</summary>

- `reads_qc/longreads/porechop/`
  - `*.fastq.gz`: The trimmed FASTQ file
  - `*.log*`: Log file

- `reads_qc/longreads/filtlong/`
  - `*.fastq.gz`: The trimmed FASTQ file
  - `*.log*`: Log file

- `reads_qc/longreads/rasusa/`
  - `*.fastq.gz`: The downsampled FASTQ file
  - `*.log*`: Log file with downsampling statistics

</details>

### Long Read RAW QC

These steps perform long read QC for input data (if provided).

Please refer to the documentation of [NanoPlot](https://github.com/wdecoster/NanoPlot), [PycoQC](https://a-slide.github.io/pycoQC/) and [ToulligQC](https://github.com/GenomiqueENS/toulligQC) if you want to know more about the plots created by these tools.

<details markdown="1">
<summary>Output files</summary>

- `reads_qc/longreads/nanoplot/`: Various plots in HTML and PNG format

- `reads_qc/longreads/pycoqc/`
  - `*_pycoqc.html`: QC report in HTML format
  - `*_pycoqc.json`: QC report in JSON format

- `reads_qc/longreads/toulligqc/`
  - `*/report.html`: QC report in HTML format

Example plot from Nanoplot:

![Nanoplot](images/nanoplot.png)

Example plot from ToulligQC:

![ToulligQC](images/toulligqc.png)

</details>

## Taxonomic classification

This QC step classifies your reads using [Kraken2](https://ccb.jhu.edu/software/kraken2/) a k-mer based approach. This helps to identify samples that have purity
issues. Ideally you will not want to assemble reads from samples that are contaminated or contain
multiple species. If you like to visualize the report, try
[Pavian](https://github.com/fbreitwieser/pavian) or [Krakey](http://krakey.info/).

<details markdown="1">
<summary>Output files</summary>

- `taxonomy/kraken2/shortreads/`
  - `*.kraken2.report.txt`: Classification of short reads in the Kraken(1) report format.
- `taxonomy/kraken2/longreads/`
  - `*_longreads.kraken2.report.txt`: Classification of long reads in the Kraken(1) report format.

See [webpage](http://ccb.jhu.edu/software/kraken/MANUAL.html#sample-reports) for more details.

Exemplary Kraken2 report screenshot:

![Kraken2 report](images/kraken2.png)

</details>

## Reads QC and Sample purity

The pipeline includes a dedicated step for short and long reads QC as well as contamination analysis using [Kmerfinder](https://bitbucket.org/genomicepidemiology/kmerfinder/src/master/). This process helps assess the quality and purity of the samples.

<details markdown="1">
<summary>Output files</summary>

- `taxonomy/kmerfinder/{ID}/`
  - `*_results.txt`: Kmerfinder report table containing reads QC results and taxonomic information.
- `taxonomy/kmerfinder/`
  - `kmerfinder_summary.csv`: A CSV file containing the most relevant results of all samples analyzed with Kmerfinder.

</details>

## Assembly Output

Trimmed reads are assembled with [Unicycler](https://github.com/rrwick/Unicycler) or [MEGAHIT](https://github.com/voutcn/megahit) in `short` assembly mode. In `hybrid` mode, [Unicycler](https://github.com/rrwick/Unicycler) and [Dragonflye](https://github.com/rpetit3/dragonflye) are available. For long-read assembly, the pipeline supports [Unicycler](https://github.com/rrwick/Unicycler), [Canu](https://github.com/marbl/canu), [Miniasm](https://github.com/lh3/miniasm), [Flye](https://github.com/mikolmogorov/Flye), [Raven](https://github.com/lbcb-sci/raven), [Dragonflye](https://github.com/rpetit3/dragonflye), and [Autocycler](https://github.com/rrwick/Autocycler).
Unicycler is a pipeline on its own, which at least for Illumina reads mainly acts as a frontend to Spades with added polishing steps.

With the default `--assembly_type auto`, nf-core/bacass detects the read type for each sample and runs only compatible assemblers.
Sample IDs include a `-short`, `-long`, or `-hybrid` suffix before the assembler name by default; this can be disabled with `--assembly_type_label false`.
With an explicit `--assembly_type`, the read-type suffix is omitted. Assembler names and polishing tool names are still appended to the sample ID.

<details markdown="1">
<summary>Output files</summary>

- `assembly/unicycler/`
  - `*-unicycler.scaffolds.fa`: Final assembly in fasta format
  - `*-unicycler.assembly.gfa`: Final assembly in Graphical Fragment Assembly (GFA) format
  - `*-unicycler.unicycler.log`: Log file summarizing steps and intermediate results on the Unicycler execution

Check out the [Unicycler documentation](https://github.com/rrwick/Unicycler) for more information on Unicycler output.

- `assembly/megahit/`
  - `*-megahit.contigs.fa.gz`: Final assembly in FASTA format
  - `*-megahit.log`: Log file summarizing MEGAHIT execution

Check out the [MEGAHIT documentation](https://github.com/voutcn/megahit) for more information on MEGAHIT output.

- `assembly/canu/`
  - `*-canu.contigs.fasta.gz`: Final assembly in fasta format
  - `*-canu.report`: Log file summarizing steps and intermediate results

Check out the [Canu documentation](https://canu.readthedocs.io/en/latest/index.html) for more information on Canu output.

- `assembly/miniasm/`
  - `*-miniasm.fasta.gz`: Assembly in Fasta format
  - `*-miniasm_assembly_consensus.fasta.gz`: Consensus assembly in fasta format (polished by Racon)

Check out the [Miniasm documentation](https://github.com/lh3/miniasm) for more information on Miniasm output.

- `assembly/flye/`
  - `*-flye.assembly.fasta.gz`: Assembly in Fasta format

Check out the [Flye documentation](https://github.com/mikolmogorov/Flye) for more information on Flye output.

- `assembly/raven/`
  - `*-raven.fasta.gz`: Assembly in Fasta format

Check out the [Raven documentation](https://github.com/lbcb-sci/raven) for more information on Raven output.

- `assembly/dragonflye/`
  - `*-dragonflye.fa`: Assembly in Fasta format
  - `*-dragonflye.dragonflye.log`: Log file containing the report of the dragonflye process

Checkout the [Dragonflye](https://github.com/rpetit3/dragonflye) documentation for more information of the Dragonflye output.

- `assembly/autocycler/`
  - `<assembler>/<sample>-<subset>-<assembler>*.fasta.gz`: Assembly of `assembler` and `sample` of `subset`. Also includes other assembler-specific files as detailed above.
- `assembly/autocycler/combine/`
  - `<sample>-autocycler/consensus_assembly.fasta`: Assembly of `sample` in Fasta format
  - `<sample>-autocycler/consensus_assembly.gfa`: Assembly of `sample` in Graphical Fragment Assembly (GFA) format
  - `<sample>-autocycler/consensus_assembly.yaml`: Assembly statistics of `sample` in yaml format

Checkout the [Autocycler](https://github.com/rrwick/Autocycler) documentation for more information of the Autocycler output.

</details>

### Polished assemblies

Assemblies that include ONT long reads, including hybrid assemblies, can be polished using [Medaka](https://github.com/nanoporetech/medaka) or [NanoPolish](https://github.com/jts/nanopolish). Nanopolish requires Fast5 files.

Long-read-only assemblies can also be polished with short reads. This applies when `--assembly_type long` is forced and the samplesheet supplies short reads. By default, the pipeline runs [Polypolish](https://github.com/rrwick/Polypolish) and then [pypolca](https://github.com/gbouras13/pypolca), both with `--careful`. Use `--skip_polypolish` or `--skip_pypolca` to skip either tool.

Medaka or Nanopolish runs first when enabled. The final assembly is the pypolca output when pypolca runs, otherwise the Polypolish output when Polypolish runs, otherwise the output of the preceding step. Each polishing step appends its name to the sample ID, for example `sample-miniasm-medaka-polypolish-pypolca` with Medaka enabled, or `sample-miniasm-polypolish-pypolca` with Medaka skipped. Samples without short reads keep the ID from the preceding step, for example `sample-miniasm-medaka`, or `sample-miniasm` when Medaka is skipped.

<details markdown="1">
<summary>Output files</summary>

- `assembly/polishing/medaka/*_polished_genome.fa`
  - `*_polished_genome.fa`: Polished consensus assembly in fasta format
  - `calls_to_draft.bam`: Alignment in bam format
  - `calls_to_draft.bam.bai`: Index of alignment
  - `consensus.fasta.gaps_in_draft_coords.bed`
  - `consensus_probs.hdf`

- `assembly/polishing/nanopolish/`
  - `polished_genome.fa`: Polished consensus assembly in fasta format

- `assembly/polishing/polypolish/`
  - `*-polypolish.fasta`: Polypolish-polished assembly in fasta format

- `assembly/polishing/pypolca/<polished_sample_id>/`
  - `*_corrected.fasta`: pypolca-corrected assembly in fasta format
  - `*.vcf`: Variants used for correction
  - `*.report`: pypolca report

</details>

## Assembly QC with QUAST and BUSCO

The assembly QC is performed with [QUAST](http://quast.sourceforge.net/quast) for all assemblies in one report. It reports multiple metrics including number of contigs, N50, lengths etc in form of an html report. It further creates an HTML file with integrated contig viewer (Icarus).
It also runs [BUSCO](https://busco.ezlab.org/), a software which assess genome quality based on the presence of lineage-specific single-copy orthologs

<details markdown="1">
<summary>Output files</summary>

- `assembly_qc/quast/report/`
  - `icarus.html`: QUAST's contig browser as HTML
  - `report.html`: QUAST assembly QC as HTML report
  - `report.pdf`: QUAST assembly QC as pdf
  - `icarus.html`: QUAST's contig browser as HTML
  - `report.html`: QUAST assembly QC as HTML report
  - `report.pdf`: QUAST assembly QC as pdf

- `assembly_qc/busco/`: BUSCO reports
  - `<SampleName>-<Assembler>-<PolishingMethod>-<BuscoLineage>-busco.batch_summary.txt`: BUSCO batch summary
  - `<SampleName>-<Assembler>-<PolishingMethod>-<BuscoLineage>-busco.log`: BUSCO execution log.
  - `short_summary.specific.<BuscoLineage>.<SampleName>-<Assembler>-<AssemblyFileName>.txt`: BUSCO short summary in text format.
  - `short_summary.specific.<BuscoLineage>.<SampleName>-<Assembler>-<AssemblyFileName>.json`: BUSCO short summary in JSON format.

![QUAST QC](images/quast.png)

![Icarus](images/icarus.png)

</details>

## Annotation

By default, the assembly is annotated with [Prokka](https://github.com/tseemann/prokka) which acts as frontend for several annotation tools and includes rRNA and ORF predictions. Alternatively, on request, the assembly is annotated with [Bakta](https://github.com/oschwengers/bakta), [DFAST](https://github.com/nigyta/dfast_core) or [LIFTOFF](https://github.com/agshumate/Liftoff).

<details markdown="1">
<summary>Output files</summary>

- `annotation/prokka/{ID}/`
  - `*.gff`: Annotation in gff format
  - `*.txt`: Annotation in text format
  - `*.faa`: Protein sequences in fasta format

See [Prokka's documentation](https://github.com/tseemann/prokka#output-files) for a full description of all output files.

![Prokka annotation](images/prokka.png)

- `annotation/bakta/{ID}/`
  - `*.gff3`: Annotations in gff3 format
  - `*.txt`: Summary in txt format
  - `*.faa`: CDS/sORF amino acid sequences in fasta format

See [Baktas's documentation](https://github.com/oschwengers/bakta#output) for a full description of all output files.

- `annotation/dfast/{ID}_results/`
  - `genome.gff`: Annotation in gff format
  - `statistics.txt`: Annotation statistics in text format
  - `protein.faa`: Protein sequences in fasta format

- `annotation/liftoff/`
  - `{ID}.gff3`: Annotation in gff format
  - `{ID}.polished.gff3`: Polished lifted annotations in gff format
  - `{ID}.unmapped.txt`: Unmapped reference annotations

See [LIFTOFF's documentation](https://github.com/agshumate/Liftoff#output) for a full description of all output files.

</details>

## Report

[MultiQC](http://multiqc.info) generates a single HTML report summarising pipeline QC results for all samples. Further statistics are available in the report data directory, and software versions are included for traceability. For more information about MultiQC reports, see <http://multiqc.info>.

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.
  - `summary_assembly_metrics_mqc.csv`: custom table containing most relevant assembly QC metrics.

</details>

### Pipeline information

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
