****************************************************
Modules for *Klebsiella oxytoca* species complex
****************************************************

.. _kosc__mlst:

.. code-block:: Python

   --preset kosc

.. figure:: _static/kleborate_species_tree.png
   :align: center
   :width: 90%
   :alt: Klebsiella species tree

These modules will be run if the ``general__species``\   module confirms the input assembly as a member of the *K. oxytoca* species complex (KoSC) labelled in the tree above, and listed in the table below. 

.. list-table::

   * - Klebsiella oxytoca

   * - Klebsiella grimontii

   * - Klebsiella michiganensis

   * - Klebsiella pasteurii

   * - Klebsiella huaxiensis

   * - Klebsiella spallanzanii

   * - Klebsiella mammaliorum 

   * - Klebsiella Taxon 1

   * - Klebsiella Taxon 2

MLST
---------

.. code-block:: Python

   -m kosc__mlst

Genomes identified as belonging to the *K. oxytoca* species complex are subjected to MLST using the 7-locus scheme described at the  *K. oxytoca* `\at PubMLST <https://pubmlst.org/organisms/klebsiella-oxytoca>`_.

A copy of the MLST alleles and ST definitions is stored in the ``data/`` directory of this module.


Parameters
+++++++++++++++++++++++

``--klebsiella_oxytoca_complex__mlst_min_identity`` 

Minimum alignment percent identity for klebsiella_oxytoca_complex MLST (default: 90.0)

``--klebsiella_oxytoca_complex__mlst_min_coverage`` 

Minimum alignment percent coverage for klebsiella_oxytoca_complex MLST (default: 80.0)

``--klebsiella_oxytoca_complex__mlst_required_exact_matches``

At least this many exact matches are required to call an ST (default: 3)


Outputs
++++++++++++++++++++

Output of the KoSC MLST module is the following columns:

.. list-table::

   * - **Column name**
     - **Content**

   * - ST
     - sequence type

   * - gapA, infB, mdh, pgi, phoE, rpoB, tonB
     - allele number

* Kleborate makes an effort to report the closest matching ST if a precise match is not found.
* Imprecise allele matches are indicated with a ``*``.
* Imprecise ST calls are indicated with ``-nLV``\ , where n indicates the number of loci that disagree with the ST reported. So ``258-1LV`` indicates a single-locus variant (SLV) of ST258, i.e. 6/7 loci match ST258.


.. _kosc__kaptive:

K and O locus typing
-----------------------------------------

.. code-block:: Python

   -m kosc__kaptive

This module will run the `Kaptive <https://github.com/klebgenomics/kaptive>`_ v3 tool to identify capsule (K) and O antigen loci based on the *K. oxytoca* species complex `database <https://github.com/klebgenomics/KoSC-surface-antigen-loci>`_ described in this `paper <https://doi.org/10.64898/2026.07.16.739023>`_. See the `Kaptive documentation <https://klebgenomics.github.io/Kaptive/index.html>`_ for more details of how Kaptive works, tutorials, and citations.


Parameters
+++++++++++++++++++

``-kosc_k``

Kaptive database for Kosc K-locus typing

``-kosc_o``

Kaptive database for Kosc O-locus typing



Outputs
+++++++

Kaptive results are output in the following columns:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - **Column name**
     - **Content**
   * - K_locus
     - The K locus type which most closely matches the assembly.
   * - K_type
     - The predicted capsule serotype/phenotype of the assembly.
   * - K_locus_confidence
     - Typeable or Untypeable.
   * - K_locus_problems
     - Characters indicating issues with the K locus match (see problems).
   * - K_locus_identity
     - Weighted percent identity of the best matching K locus to the assembly.
   * - K_Missing_expected_genes
     - A string listing the gene names of expected K locus genes that were not found.
   * - K_Truncated_genes_details
     - Truncated genes in the K locus.
   * - K_Extra_genes_details
     - Extra genes found in the locus.
   * - Kaptive_version
     - Version of Kaptive.
   * - O_locus
     - The O locus type which most closely matches the assembly.
   * - O_type
     - The predicted O antigen serotype/phenotype of the assembly.
   * - O_locus_confidence
     - Typeable or Untypeable.
   * - O_locus_problems
     - Characters indicating issues with the O locus match (see problems).
   * - O_locus_identity
     - Weighted percent identity of the best matching O locus to the assembly.
   * - O_Missing_expected_genes
     - A string listing the gene names of expected O locus genes that were not found.
   * - O_Truncated_genes_details
     - Truncated genes in the O locus.
   * - O_Extra_genes_details
     - Extra genes found in the locus.
  


.. _kosc__amr:


Antimicrobial resistance
------------------------

.. code-block:: Python

   -m kosc__amr

This module screens input genomes for acquired antimicrobial resistance genes and known resistance-associated point mutations using the `AMRFinderPlus tool <https://doi.org/10.1038/s41598-021-91456-0>`_. Identified determinants are grouped by drug class.


Parameters
++++++++++++++++++

``--organism``

Used to screen for point mutations in species-specific resistance markers (default Klebsiella oxytoca).

``-t , --threads`` 

Number of threads to use for alignment.


Kleborate assigns the detected AMR determinants to output columns according to their AMRFinderPlus class, subclass and, where applicable, subtype:

* Beta-lactam resistance determinants are further classified using the AMRFinderPlus ``Subclass`` field. Determinants associated with carbapenem resistance, extended-spectrum beta-lactamases (ESBLs) and beta-lactamase inhibitors are assigned to the ``Bla_Carb``, ``Bla_ESBL_acquired`` and ``Bla_inhibitor`` columns, respectively. Other beta-lactam determinants are assigned to ``Bla_acquired``, while ``CEPHALOTHIN`` determinants are reported in ``Bla_chr``.

* The ``blaOXY`` point mutations are assigned to the ``OXY_mutations`` column, whereas other ``blaOXY`` alleles are reported in ``Bla_chr``.

* Quinolone resistance determinants are separated according to their subtype. Point mutations are assigned to ``Quinolones_mut``, while other quinolone determinants are reported in ``Quinolones``. 

* Determinants with element symbols beginning with ``fosA``, ``oqxA`` or ``oqxB`` are excluded from the  Kleborate output.

* Other AMR determinants including EFFLUX, are grouped under ``Other Classes``.

Gene symbols are annotated with ``?`` when reference coverage is below 100% and ``*`` when sequence identity is below 100%


Mapping of AMRFinderPlus classes and subclasses to Kleborate columns
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

.. list-table::
   :header-rows: 0

   * - **Column name**
     - **Markers assigned as NCBI class/subclass**

   * - ``Aminoglycosides``
     - AMINOGLYCOSIDE

   * - ``Colistin``
     - COLISTIN

   * - ``Fosfomycin``
     - FOSFOMYCIN (excluding markers whose element symbols start with ``fosA``)

   * - ``Macrolides``
     - MACROLIDE

   * - ``Phenicols``
     - PHENICOL

   * - ``Quinolones``
     - QUINOLONE, FLUOROQUINOLONE (excluding point mutations)

   * - ``Quinolones_mut``
     - QUINOLONE, FLUOROQUINOLONE (subtype POINT or POINT_DISRUPT)

   * - ``Rifamycin``
     - RIFAMYCIN

   * - ``Sulfonamides``
     - SULFONAMIDE

   * - ``Tetracyclines``
     - TETRACYCLINE

   * - ``Tigecycline``
     - TIGECYCLINE

   * - ``Trimethoprim``
     - TRIMETHOPRIM

   * - ``Bla_chr``
     - CEPHALOTHIN; non-point ``blaOXY`` detections

   * - ``OXY_mutations``
     - ``blaOXY`` point mutations (subtype POINT or POINT_DISRUPT)

   * - ``Bla_acquired``
     - BETA-LACTAM with subclass BETA-LACTAM or any other unmapped subclass

   * - ``Bla_ESBL_acquired``
     - BETA-LACTAM with subclass CEPHALOSPORIN

   * - ``Bla_Carb``
     - BETA-LACTAM with subclass CARBAPENEM

   * - ``Bla_inhibitor``
     - BETA-LACTAM with subclass TANIBORBACTAM, AMOXICILLIN-CLAVULANIC ACID, PIPERACILLIN-TAZOBACTAM, TICARCILLIN-CLAVULANIC ACID, SULBACTAM-DURLOBACTAM, CEFTAZIDIME-AVIBACTAM, TAZOBACTAM or BETA-LACTAMASE INHIBITOR

   * - ``Other Classes``
     - Any other AMR class not explicitly mapped to the output columns above.

   * - ``Excluded from output``
     - Markers with element symbols starting with ``fosA``, ``oqxA`` or ``oqxB``.


Outputs
++++++++++++++++++

Results of the *Klebsiella oxytoca* AMR module are grouped by drug class:


.. list-table::
   :header-rows: 0

   * - **Column name**
     - **Markers assigned as NCBI class/subclass or other assignment rules**

   * - ``Aminoglycosides``
     - AMINOGLYCOSIDE

   * - ``Colistin``
     - COLISTIN

   * - ``Fosfomycin``
     - FOSFOMYCIN (excluding ``fosA`` alleles)

   * - ``Macrolides``
     - MACROLIDE

   * - ``Phenicols``
     - PHENICOL

   * - ``Quinolones``
     - QUINOLONE, FLUOROQUINOLONE alleles

   * - ``Quinolones_mut``
     - QUINOLONE, FLUOROQUINOLONE 

   * - ``Rifamycin``
     - RIFAMYCIN

   * - ``Sulfonamides``
     - SULFONAMIDE

   * - ``Tetracyclines``
     - TETRACYCLINE

   * - ``Tigecycline``
     - TIGECYCLINE

   * - ``Trimethoprim``
     - TRIMETHOPRIM

   * - ``Bla_chr``
     -  ``blaOXY`` alleles

   * - ``OXY_mutations``
     - ``blaOXY`` point mutations 

   * - ``Bla_acquired``
     - BETA-LACTAM with subclass ``BETA-LACTAM`` or any unmapped subclass

   * - ``Bla_ESBL_acquired``
     - BETA-LACTAM with subclass ``CEPHALOSPORIN``

   * - ``Bla_Carb``
     - BETA-LACTAM with subclass ``CARBAPENEM``

   * - ``Bla_inhibitor``
     - BETA-LACTAM with subclass TANIBORBACTAM, AMOXICILLIN-CLAVULANIC ACID, PIPERACILLIN-TAZOBACTAM, TICARCILLIN-CLAVULANIC ACID, SULBACTAM-DURLOBACTAM, CEFTAZIDIME-AVIBACTAM, TAZOBACTAM or BETA-LACTAMASE INHIBITOR; also the INHIBITOR class

   * - ``Other Classes``
     - Any other AMR class including EFFLUX.

``fosA``, ``oqxA`` and ``oqxB`` markers are excluded from theoutput.
