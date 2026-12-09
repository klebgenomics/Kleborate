****************************************************
Modules for *Klebsiella oxytoca* species complex
****************************************************

.. _kosc__mlst:

.. code-block:: Python

   --preset kosc

These modules will be run if the ``general__species``\   module confirms the input assembly as a member of the *K. oxytoca* species complex (KoSC) labelled in the tree and/or listed in the table below. 

.. figure:: _static/kleborate_species_tree.png
   :align: center
   :width: 90%
   :alt: Klebsiella species tree

.. list-table::

   * - Species
     - Phylogroup
     - Reference
   * - *Klebsiella michiganensis*
     - Ko1
     - `Saha, R. 2013 Curr Microbiol 66(1):72-8 <https://doi.org/10.1007/s00284-012-0245-x>`_
   * - *Klebsiella oxytoca*
     - Ko2
     - `Brisse, S. 2006 in The prokaryotes, section 3.3, p159–196 <https://doi.org/10.1007/0-387-30746-X_8>`_
   * - *Klebsiella spallanzanii*
     - Ko3
     - `Merla, C. 2019 Front Microbiol 25(10):2360 <https://doi.org/10.3389/fmicb.2019.02360>`_
   * - *Klebsiella pasteurii*
     - Ko4
     - `Merla, C. 2019 Front Microbiol 25(10):2360 <https://doi.org/10.3389/fmicb.2019.02360>`_
   * - *Klebsiella grimontii*
     - Ko6
     - `Passet & Brisse. 2018 Int J Sys Evol Microbiol 68(1):377-381 <https://doi.org/10.1099/ijsem.0.002517>`_
   * - *Klebsiella huaxiensis*
     - Ko8
     - `Hu, Y. 2019 Int J Sys Evol Microbiol 60(1):333-336 <https://doi.org/10.1099/ijsem.0.003102>`_
   * - *Klebsiella mammaliorum* / Klebsiella Taxon 3
     - -
     - `Yang, J. 2022 Clin Microbiol Rev 35(1):e00006-21 <https://doi.org/10.1128/CMR.00006-21>`_
   * - Klebsiella Taxon 1
     - -
     - `Yang, J. 2022 Clin Microbiol Rev 35(1):e00006-21 <https://doi.org/10.1128/CMR.00006-21>`_
   * - Klebsiella Taxon 2
     - -
     - `Yang, J. 2022 Clin Microbiol Rev 35(1):e00006-21 <https://doi.org/10.1128/CMR.00006-21>`_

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


Kleborate assigns detected AMR determinants to output columns according to their AMRFinderPlus class, subclass and, where applicable, subtype:

* Beta-lactam resistance determinants are further classified using the AMRFinderPlus ``Subclass`` field. Determinants associated with carbapenem resistance, extended-spectrum beta-lactamases (ESBLs) and beta-lactamase inhibitors are assigned to the ``Bla_Carb``, ``Bla_ESBL_acquired`` and ``Bla_inhibitor`` columns, respectively. Other beta-lactam determinants are assigned to ``Bla_acquired``.

* *bla*OXY core genes, which confer intrinsic resistance to penicillins, are reported in the ``Bla_chr`` column to distinguish the chromosomal beta-lactamase from acquired beta-lactamases. Mutations in the *bla*OXY promoter that can increase gene expression and have been associated with resistance to third-generation cephalosporins are reported separately in the ``OXY_mutations`` column. 

* Quinolone resistance determinants are separated according to their subtype. Point mutations are assigned to ``Quinolones_mut``, while other quinolone alleles are reported in ``Quinolones``. 

* The core genes *oqxAB* and *fosA*, which are present in most *Ko*SC species and are not considered clinically relevant, are excluded from the main Kleborate output. 

* Other AMR determinants, including EFFLUX classes, are grouped under ``Other Classes``.

Gene symbols are annotated with ``?`` when reference coverage is below 100% and ``*`` when sequence identity is below 100%.


Mapping of AMRFinderPlus classes and subclasses to Kleborate columns
++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

.. list-table::
   :header-rows: 0

   * - **AMRFinderPlus Class**
     - **AMRFinderPlus Subclass**
     - **Other logic / condition**
     - **Kleborate output column**
   * - AMINOGLYCOSIDE
     - —
     - —
     - Aminoglycosides
   * - COLISTIN
     - —
     - —
     - Colistin
   * - FOSFOMYCIN
     - —
     - Does not start with fosA
     - Fosfomycin
   * - FOSFOMYCIN
     - —
     - Starts with fosA
     - Not reported
   * - MACROLIDE
     - —
     - —
     - Macrolides
   * - PHENICOL
     - —
     - —
     - Phenicols
   * - QUINOLONE
     - —
     - Subtype does not start with POINT
     - Quinolones
   * - FLUOROQUINOLONE
     - —
     - Subtype does not start with POINT
     - Quinolones
   * - QUINOLONE
     - —
     - Subtype starts with POINT (including POINT_DISRUPT)
     - Quinolones_mut
   * - FLUOROQUINOLONE
     - —
     - Subtype starts with POINT (including POINT_DISRUPT)
     - Quinolones_mut
   * - RIFAMYCIN
     - —
     - —
     - Rifamycin
   * - SULFONAMIDE
     - —
     - —
     - Sulfonamides
   * - TETRACYCLINE
     - —
     - —
     - Tetracyclines
   * - TIGECYCLINE
     - —
     - —
     - Tigecycline
   * - TRIMETHOPRIM
     - —
     - —
     - Trimethoprim
   * - CEPHALOTHIN
     - —
     - —
     - Bla_chr
   * - BETA-LACTAM
     - BETA-LACTAM
     - Subclass is BETA-LACTAM
     - Bla_acquired
   * - BETA-LACTAM
     - BETA-LACTAM
     - Any other subtype
     - Bla_acquired
   * - BETA-LACTAM
     - CARBAPENEM
     - —
     - Bla_Carb
   * - BETA-LACTAM
     - CEPHALOSPORIN
     - —
     - Bla_ESBL_acquired
   * - BETA-LACTAM
     - CEPHALOSPORIN
     - Subtype starts with POINT (including POINT_DISRUPT)
     - OXY_mutations
   * - BETA-LACTAM
     - TANIBORBACTAM
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - AMOXICILLIN-CLAVULANIC ACID
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - PIPERACILLIN-TAZOBACTAM
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - TICARCILLIN-CLAVULANIC ACID
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - SULBACTAM-DURLOBACTAM
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - CEFTAZIDIME-AVIBACTAM
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - TAZOBACTAM
     - —
     - Bla_inhibitor
   * - BETA-LACTAM
     - BETA-LACTAMASE INHIBITOR
     - —
     - Bla_inhibitor
   * - INHIBITOR
     - —
     - —
     - Bla_inhibitor
   * - Any other AMR class
     - —
     - Includes EFFLUX and other classes
     - Other Classes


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
