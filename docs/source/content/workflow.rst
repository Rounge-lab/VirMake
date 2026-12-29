========
Workflow
========

.. _header-workflow:

Overview
--------

.. only:: html

   .. raw:: html
      :file: ../_static/workflow-overview.svg

.. only:: not html

   .. figure:: /_static/workflow-overview.svg
      :alt: Overview of the VirMake workflow
      :width: 80%
      :align: center

      Overview of the **VirMake** workflow.

Pre-processing & QC
-------------------

QC uses the read declarations in ``samples.tsv`` rather than inferring
processing state from output files or input-directory settings.

* Raw short reads are processed with fastp, then assessed with FastQC.
* Supplied-QC short reads skip fastp and are assessed directly with FastQC.
* Contigs-only samples have no QC artifacts.

QC supports single-end and paired-end short-read declarations. This does
not imply that every downstream analysis tool supports both layouts.

To run this stage on its own:

.. code-block:: console

    virmake run myrun qc --dryrun
    virmake run myrun qc --cores 4

Raw-read preprocessing
^^^^^^^^^^^^^^^^^^^^^^

`fastp <https://github.com/OpenGene/fastp>`_ processes raw reads using
the defaults of the installed tool version, apart from the workflow's
input, output, reporting and thread settings.

Single-end samples use one input file. Paired-end samples use both mates
in one fastp invocation.

Generated reads are written to:

.. code-block:: text

    results/output/reads/reads_qc/{sample}_1.fastq.gz
    results/output/reads/reads_qc/{sample}_2.fastq.gz # paired-end only

The fastp JSON report is retained at:

.. code-block:: text

    results/output/qc/fastp/{sample}.json

.. note::

   ``keep_qc_reads`` controls retention of generated processed reads.
   When disabled, those reads are temporary and may be removed after
   their consumers finish. Their filenames do not change.

   Reads supplied through ``--qc-reads`` remain at their declared input
   locations and are not removed by this setting.

FastQC assessment
^^^^^^^^^^^^^^^^^

`FastQC <https://github.com/s-andrews/FastQC>`_ assesses each declared
short-read file separately: processed reads for raw samples, or the
original supplied files for samples declared as ``qc``.

Persistent FastQC data files are stored at:

.. code-block:: text

    results/output/qc/fastqc/{sample}_1_fastqc_data.txt
    results/output/qc/fastqc/{sample}_2_fastqc_data.txt # paired-end only

Artifact verification and completion
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

After producing the reports, VirMake verifies them with ``workflow-coda``.
Successful completion writes:

.. code-block:: text

    results/output/qc_manifest.json

This records the retained QC files and their verification status.
Invalid or missing required results prevent successful completion.

.. important::

   Successful QC completion means that the expected reports were produced and
   passed verification. It does not require FastQC modules to pass or establish
   that the reads are suitable for biological analysis.

   Raw reads are filtered and trimmed by fastp during preprocessing.
   FastQC results, however, do not further exclude reads or samples from
   downstream analysis. Users should review the quality metrics and
   decide whether the data meet their own analysis requirements.

----

Assembly
--------

VirMake assembles paired-end short reads using ``metaSpades`` or ``megahit``,
selected with ``assembler`` in :doc:`config-params`. Raw reads are
preprocessed before assembly while supplied-QC reads are used directly.

Pre-assembled contigs supplied with ``--contigs`` are used instead of
assembling that sample's reads. They remain at their declared input
locations.

To run this stage on its own:

.. code-block:: console

    virmake run myrun assembly --dryrun
    virmake run myrun assembly --cores 8

.. note::

   Assembly is usually the most time-consuming step. Larger read datasets
   may require more cores, memory and runtime. Review ``threads`` in
   ``config/params.yaml`` and provide a suitable core budget with
   ``--cores`` when running locally.

   For metaSPAdes, memory and runtime requests increase on retries
   according to a resource ladder. For large datasets, consider whether
   the ladder's limits are sufficient; see :doc:`config-hpc`.

Generated contigs are written to:

.. code-block:: text

    results/output/contigs/{sample}_contigs.fasta

``keep_assembly`` controls whether generated contigs are retained after
their consumers finish. Supplied contigs are never removed.

Assembly evaluation
^^^^^^^^^^^^^^^^^^^

When enabled, `MetaQUAST <https://quast.sourceforge.net/metaquast>`_
evaluates generated and supplied assemblies against the configured
RefSeq viral reference. Enable or disable it with
``rule_inclusion.all.metaquast``.

Results are retained at:

.. code-block:: text

    results/output/assembly/metaquast/report.tsv
    results/output/assembly/metaquast/summary/*.tsv

``report.tsv`` contains assembly metrics evaluated against the combined
reference. The summary tables contain selected metrics for individual
reference evaluations. ``min_contig_size`` sets the minimum contig length
used for evaluation.

Provenance and completion
^^^^^^^^^^^^^^^^^^^^^^^^^

``results/output/assembly/provenance.json`` records whether each assembly
was generated or supplied, observed assembler and MetaQUAST versions,
and the reference database build identifier and FASTA checksum.
The original assembler is not inferred for supplied contigs.

VirMake verifies the provenance record and enabled MetaQUAST tables with
``workflow-coda``. Successful verification writes:

.. code-block:: text

    results/output/assembly_manifest.json

Verification checks the declared report formats and required fields;
it does not establish biological correctness. Review the assembly
metrics before interpreting downstream results.

----

Viral Identification
--------------------

Viral sequences are identified from generated or supplied contigs using
`VirSorter2 <https://github.com/jiarong/VirSorter2>`_ or
`geNomad <https://github.com/apcamargo/genomad/>`_ (default), selected with
``identifier`` in :doc:`config-params`.

For VirSorter2, identification cutoffs are configured through
``virsorter2.id.*``.

To run identification and dereplication:

.. code-block:: console

    virmake run myrun identification --dryrun
    virmake run myrun identification --cores 8

This also runs any required upstream processing.

Identified sequences are assessed with
`CheckV <https://bitbucket.org/berkeleylab/CheckV>`_ and selected according
to the configured ``quality_threshold``.

The main retained results are:

.. code-block:: text

    results/output/identification/viral_contigs/{sample}.fasta
    results/output/identification/checkv/{sample}_quality_summary.tsv
    results/output/identification/predictions/{sample}/gathered_quality_tables.tsv
    results/output/identification/predictions/{sample}/representative_virus_predictions.tsv
    results/output/identification/predicted_viruses/{sample}.fasta

``viral_contigs`` contains the identifier's viral sequence predictions.
``predicted_viruses`` contains the selected sequences used for
dereplication. The prediction tables provide quality assessments and
selection information.

Tool-specific results are also retained:

* geNomad summary files are stored under
  ``results/output/identification/genomad/{sample}/summary/``.
* VirSorter2 scores are stored at
  ``results/output/identification/virsorter2/{sample}-final-viral-score.tsv``.

----

Dereplication
-------------

Selected viral sequences from all samples are clustered into vOTUs with
`Galah <https://github.com/wwood/galah>`_ as part of the ``identification``
stage.

Clustering uses ``dereplication.ani``, ``dereplication.precluster_ani`` and
``dereplication.min_aligned_fraction`` in :doc:`config-params`.  vOTU names are
controlled by ``dereplication.vOTU_prefix`` and the related naming settings.

Results are retained at:

.. code-block:: text

    results/output/identification/galah/vOTUs.fasta
    results/output/identification/galah/clusters.tsv
    results/output/identification/galah/old_to_new_ids.tsv
    results/output/identification/galah/prediction_quality.tsv
    results/output/identification/galah/summary.json

``vOTUs.fasta`` contains one representative sequence per vOTU.
``clusters.tsv`` links every selected sequence to its representative
and vOTU. ``old_to_new_ids.tsv`` maps the original representative
sequence headers to their new vOTU names.

The quality table and summary provide information about the
dereplicated results.

.. note::

   If no sequences remain after selection, there is nothing to
   dereplicate. The identification stage can still complete successfully,
   producing an empty vOTU FASTA and tables containing only their headers.
   This means that no sequences were retained under the selected
   identification and filtering settings; it does not establish that
   the samples contain no viruses.

Provenance and completion
^^^^^^^^^^^^^^^^^^^^^^^^^

``results/output/identification/provenance.json`` records the samples,
software versions, database checks, analysis settings and whether
CheckV or dereplication was skipped because there were no sequences
to process.

VirMake checks the required result tables and provenance record before
marking identification as complete. Successful verification writes:

.. code-block:: text

    results/output/identification_manifest.json

Missing or invalid required results prevent successful completion.
Verification checks the expected result formats and required information;
it does not establish biological correctness. Review the predictions
and quality assessments before interpreting downstream results.

----

Mapping & Microdiversity
------------------------

VirMake maps declared single-end or paired-end short reads to the
representative vOTUs using `Bowtie2
<https://github.com/BenLangmead/bowtie2>`_. Raw reads use the generated
quality-controlled files; supplied-QC reads are used directly.
Contigs-only samples do not participate in mapping.

Coverage is computed with `BBTools pileup
<https://github.com/bbushnell/BBTools>`_, and SAMtools produces per-sample
mapping summaries.

To run this stage:

.. code-block:: console

    virmake run myrun mapping --dryrun
    virmake run myrun mapping --cores 8

This also schedules required upstream processing, identification and
taxonomy results.

.. important::

   Mapping requires at least one sample with reads.

   If identification retains no representative vOTUs, VirMake skips
   read mapping and produces abundance tables containing only their
   headers. No mapping summaries or coverage measurements are produced.
   This is an empty result, not evidence of zero abundance for individual
   viruses.

Coverage and abundance
^^^^^^^^^^^^^^^^^^^^^^

``min_coverage`` is a coverage-breadth threshold expressed as a percentage,
not a sequencing-depth threshold. Features with ``Covered_percent``
below this threshold receive zero filtered mapped reads and zero
filtered median binned coverage. Features exactly at the threshold
are retained.

Filtered mapped reads are calculated as ``Plus_reads + Minus_reads``.
Relative abundance is calculated from the median binned coverage after
breadth filtering, normalized by its sum across the vOTU reference for
each sample, and rounded to five decimal places.

Missing binned coverage remains unavailable. The normalization sum
does not discard missing values, and a zero denominator remains
unavailable rather than being converted to zero.

The main retained outputs are:

.. code-block:: text

    results/output/mapping/covstats.tsv
    results/output/mapping/mapped_reads_table.tsv
    results/output/mapping/rel_abundance_table.tsv
    results/output/mapping/abundance/{sample}.taxonomy.tsv
    results/output/mapping/flagstat/{sample}_flagstat.txt
    results/output/mapping/pileup/{sample}/postfilter_base_coverage.txt.gz
    results/output/mapping/pileup/{sample}/postfilter_coverage_histogram.txt
    results/output/mapping/pileup/{sample}/postfilter_coverage_stats.txt
    results/output/mapping/pileup/{sample}/postfilter_coverage_binned.txt

Per-sample mapping summaries, coverage files and the Bowtie2 index are
produced only when representative vOTUs are available.
Sample taxonomy-abundance profiles combine mapping abundance with
the taxonomy assignments.

Index and temporary files
^^^^^^^^^^^^^^^^^^^^^^^^^

The validated Bowtie2 index and its execution and inventory records are
retained under:

.. code-block:: text

    results/output/mapping/index/

Mapping BAMs are temporary inputs shared by downstream consumers.
Snakemake may remove them after all scheduled consumers finish; they
are not retained core mapping results.

Provenance and completion
^^^^^^^^^^^^^^^^^^^^^^^^^

Producer evidence is retained under:

.. code-block:: text

    results/output/mapping/evidence/

The consolidated record is:

.. code-block:: text

    results/output/mapping/provenance.json

It records declared sample order, observed mapping-tool and R/package
versions, index execution and file inventory, coverage calculation
settings, references to identification and taxonomy manifests, and
the retained core result inventory.

Sample tool-version records are not complete command or execution
audits. Index inventory checks establish filenames and file sizes,
not binary integrity. The consolidated record is not an exhaustive
inventory of every file under ``mapping/``.

VirMake verifies the core mapping tables, taxonomy-abundance profiles
and consolidated provenance with ``workflow-coda``. Successful
verification writes:

.. code-block:: text

    results/output/mapping_manifest.json

Native mapping summaries and pileup outputs are validated during
publication and remain declared completion dependencies.
Missing or invalid required results prevent successful completion.
Verification does not establish biological correctness.

Optional microdiversity analysis
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Strain-level diversity can be analysed with `inStrain
<https://github.com/MrOlm/instrain>`_. VirMake selects samples with at
least one vOTU showing positive relative abundance for this analysis.

When samples are selected, comparison results are stored at:

.. code-block:: text

    results/output/instrain/comparison/output/comparison_comparisonsTable.tsv

If no samples are selected, VirMake records that comparison was skipped.
No comparison table is produced.
Optional inStrain results are separate from the core mapping results.

.. tip::

   inStrain can require substantial resources. Disable it by setting
   ``rule_inclusion.all.instrain`` to ``false``.

----

Taxonomy
--------

Dereplicated representative vOTUs are classified with `vConTACT3
<https://bitbucket.org/MAVERICLab/vcontact3/src>`_. VirMake runs
classification with ``--db-domain prokaryotes`` and the numeric database
release resolved during database setup.

To run this stage:

.. code-block:: console

    virmake run myrun taxonomy --dryrun
    virmake run myrun taxonomy --cores 8

This also schedules the required upstream processing, identification
and database setup and validation.

.. note::

   If identification retains no representative vOTUs, VirMake skips
   taxonomic classification and produces tables containing only their
   headers. The taxonomy stage can still complete successfully.

   These empty tables mean that no retained vOTUs were available for
   classification. They do not establish that the original samples
   contained no viruses.

Classification outputs
^^^^^^^^^^^^^^^^^^^^^^

The retained classification outputs are:

.. code-block:: text

    results/output/vcontact3/exports/final_assignments.csv
    results/output/vcontact3/vOTU_assignments.csv
    results/output/vcontact3/exports/performance_metrics.csv

When classification runs, ``final_assignments.csv`` contains the full
assignment export. ``vOTU_assignments.csv`` contains the assignments
selected for the representative vOTUs, using
``dereplication.vOTU_prefix`` and ``dereplication.vOTU_suffix``.

Assignment tables include ``Genome`` and predicted taxonomy columns
from realm through genus. ``performance_metrics.csv`` contains the
classification performance export.

When classification is skipped because there are no representative
vOTUs, these files contain only their headers. No classification
performance measurements are produced.

Assignment tables include ``Genome`` and predicted taxonomy columns from
realm through genus. ``performance_metrics.csv`` preserves the native
performance export.

.. note::

   Assignment selection uses an awk regular expression constructed as
   ``^<prefix>.*<suffix>$``. Prefix and suffix values are not escaped as
   literal text. Prefer simple naming values without regular-expression
   metacharacters.

Taxonomy assignments describe the representative vOTUs.
Per-sample taxonomy-abundance profiles under
``results/output/mapping/abundance/`` are mapping-derived outputs,
not outputs of taxonomy classification alone.

Provenance and completion
^^^^^^^^^^^^^^^^^^^^^^^^^

The retained provenance record is:

.. code-block:: text

    results/output/taxonomy/provenance.json

It records the input sequences, analysis settings, database release,
available software version information and whether classification
completed or was skipped because there were no representative vOTUs.

Database validation must report a passed integrity check before
classification starts. Provenance records the validation method and
assumes that shared database contents remain unchanged between
validation and execution.

VirMake validates required CSV columns and row widths before publication.
It then verifies the three retained CSV tables and provenance record
with ``workflow-coda``. Successful verification writes:

.. code-block:: text

    results/output/taxonomy_manifest.json

Missing or invalid required results prevent successful completion.
Verification checks declared formats and required fields; it does not
establish biological correctness or require every vOTU to receive a
classification.

----

Functional Annotation
---------------------

VirMake prepares representative vOTUs with VirSorter2 before annotating
them with `DRAM-v <https://github.com/BortonWrightonLabs/DRAM>`_.
The preparation cutoffs are controlled by
``virsorter2.for_dramv.min_length`` and
``virsorter2.for_dramv.min_score``. DRAM-v uses the configured databases
and ``min_contig_size`` setting.

To run this stage:

.. code-block:: console

    virmake run myrun function --dryrun
    virmake run myrun function --cores 8

This also runs any required upstream processing.

The main annotation and summary tables are:

.. code-block:: text

    results/output/DRAMv/annotations/annotations.tsv
    results/output/DRAMv/distilled/amg_summary.tsv
    results/output/DRAMv/distilled/vMAG_stats.tsv

When annotation runs, additional outputs include predicted gene
sequences and gene annotations. Distillation also produces
``results/output/DRAMv/distilled/product.html``.

.. note::

   If identification retains no representative vOTUs, VirMake skips
   VirSorter2 preparation and DRAM-v analysis. The annotation and
   summary tables contain only their headers; gene files and the
   HTML product report are not produced.

   Empty tables mean that there were no retained vOTUs to analyse.
   They do not establish that the samples contain no viral genes or
   functions.

   Required software environments and database preparation may still
   be needed even when annotation is skipped. An empty result does
   not necessarily make the first run quick or avoid database downloads.

Completion
^^^^^^^^^^

VirMake checks the required functional results before marking the
stage as complete. Successful verification writes:

.. code-block:: text

    results/output/function_manifest.json

These checks confirm that the expected results were produced, not
that the functional predictions are biologically correct.

.. tip::

   Required database construction is resource-intensive. Disable functional
   annotation by setting ``rule_inclusion.all.function`` to ``false``.

----

Summary Statistics
------------------

Sample-wise and vOTU-wise summary tables are generated in
``results/output/statistics/sample_stats.tsv`` and
``results/output/statistics/vOTU_stats.tsv``.

If no representative vOTUs are retained, the vOTU summary contains
only its headers. Sample summaries can still describe the input
samples, but measurements from analyses that were skipped remain
unavailable. Unavailable measurements should not be interpreted as
zero.

Output Files
^^^^^^^^^^^^

The ``rel_abundance_table.tsv`` table shows the relative abundance of each
dereplicated vOTU per sample.

.. table:: Relative abundance table example
    :width: 75%
    :widths: auto
    :align: center

    +--------+-----------+-----------+-----------+----+
    |vOTU    |Sample1    |Sample2    |Sample3    |... |
    +========+===========+===========+===========+====+
    |vOTU001 |0.4        |0.1        |0          |    |
    +--------+-----------+-----------+-----------+----+
    |vOTU002 |0.6        |0.3        |0.1        |    |
    +--------+-----------+-----------+-----------+----+
    |vOTU003 |0          |0.2        |0          |    |
    +--------+-----------+-----------+-----------+----+
    |vOTU004 |0          |0.1        |0.2        |    |
    +--------+-----------+-----------+-----------+----+
    |vOTU005 |0          |0.3        |0          |    |
    +--------+-----------+-----------+-----------+----+
    |...     |           |           |           |    |
    +--------+-----------+-----------+-----------+----+


The ``sample_stats.tsv`` table shows genome, contig, and read-level statistics
per sample. The following columns are included:

.. describe:: Genome

    * ``n_genomes``
    * ``genome_median_length``
    * ``genome_min_length``
    * ``genome_max_length``
    * ``genomes_N50``
    * ``n_provirus``
    * ``checkv_complete``
    * ``checkv_high_quality``
    * ``checkv_medium_quality``
    * ``checkv_low_quality``

.. describe:: Contig

    * ``# contigs``
    * ``Largest contig``
    * ``Total length``
    * ``N50``
    * ``N90``
    * ``n_present``

.. describe:: Read

    * ``total_reads``
    * ``mapped_reads``
    * ``mapped_percent``

The ``vOTU_stats.tsv`` table shows statistics per dereplicated vOTU. The
following columns are included:

    * ``n_genomes``
    * ``vOTU_length``
    * ``vOTU_provirus``
    * ``pangenome_median_length``
    * ``pangenome_min_length``
    * ``pangenome_max_length``
    * ``pangenome_n_provirus``
    * ``Closer``
    * ``Accession``
    * ``Status``
    * ``VC``
    * ``Level``
    * ``Host``
    * ``BaltimoreGroup``
    * ``Realm``
    * ``Kingdom``
    * ``Phylum``
    * ``Class``
    * ``Order``
    * ``Family``
    * ``Subfamily``
    * ``Genus``
    * ``n_present``
    * ``mean_present``
    * ``Gene count``
    * ``Strand switches``
    * ``potential AMG count``
    * ``Transposase present``
    * ``Possible Non-Viral Contig``
