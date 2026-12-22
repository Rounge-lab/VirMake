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

If reads were provided, quality-controlled reads are mapped to the
representative vOTUs with `Bowtie2 <https://github.com/BenLangmead/bowtie2>`_
and coverage computed with `BBTools pileup
<https://github.com/bbushnell/BBTools>`_. A genome is considered present if its
coverage exceeds ``min_coverage``. The relative abundance table is stored at
``results/output/mapping/rel_abundance_table.tsv``.

Strain-level diversity is analysed with `InStrain
<https://github.com/MrOlm/instrain>`_; results are stored in
``results/output/instrain/comparison/output/comparison_comparisonsTable.tsv``.

.. tip::

   InStrain can lead to high resource usage. Disable it by setting
   ``rule_inclusion.all.instrain`` to ``false``.

----

Taxonomy
--------

Dereplicated vOTUs are classified with `vConTACT3
<https://bitbucket.org/MAVERICLab/vcontact3/src>`_ using the default
``prokaryotes`` ``--db-domain`` option. The database version and export formats
are set through ``vcontact3.*``. Assignments are stored in
``results/output/vcontact3/vOTU_assignments.csv``.

----

Functional Annotation
---------------------

Before annotation, vOTUs are re-run through VirSorter2 with the
``--prep-for-dramv`` option and the configured cutoffs
(``virsorter2.for_dramv.min_length`` and ``virsorter2.for_dramv.min_score``),
and checked with CheckV. Annotation is done with `DRAM-v
<https://github.com/BortonWrightonLabs/DRAM>`_ using its default databases; the
minimum contig size is set by ``min_contig_size``. The output is stored in
``results/output/DRAMv/distilled/vMAG_stats.tsv``.

.. tip::

   Required database construction is resource-intensive. Disable functional
   annotation by setting ``rule_inclusion.all.function`` to ``false``.

----

Summary Statistics
------------------

Sample-wise and vOTU-wise summary tables are generated in
``results/output/statistics/sample_stats.tsv`` and
``results/output/statistics/vOTU_stats.tsv``.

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
