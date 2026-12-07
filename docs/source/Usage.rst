
########################
Usage
########################

Input files
-----------

Genome assemblies in FASTA format, one per genome (can be gzipped, i.e. *.fasta.gz). 

These can be either draft or completed assemblies (completed is better because it reduces the risk of fragmented genes/loci), but there should be one genome per input FASTA file.


Basic usage
-----------

Run with preset modules for *K. pneumoniae* species complex (KpSC), which reproduces the behaviour of Kleborate v2:

.. code-block:: Python

   kleborate -a *.fasta.gz -o kleborate_results -p kpsc --trim_headers

To include core genome MLST (cgMLST) profiling alongside the standard KpSC modules, use the ``kpsc_all`` preset:

.. code-block:: bash

   kleborate -a *.fasta.gz -o kleborate_results -p kpsc_all --trim_headers

- ``-a *.fasta.gz``: Specifies the input files (assemblies) to be analyzed (.fasta or .fasta.gz).
- ``-o``: Specifies the directory where the output files will be saved (one output file per species/complex detected).

- ``-p``: Specifies the preset modules to run:
  
  - ``kpsc``: Standard KpSC modules (matches Kleborate v2 behavior; excludes ``kpsc__cgmlst``).
  - ``kpsc_all``: Full KpSC analysis including ``kpsc__cgmlst``.
  - ``kosc``: Modules for *K. oxytoca* species complex.
  - ``escherichia``: Modules for *Escherichia* species.
- ``--trim_headers``: Trim module names from column headers in the output.


Run with specified modules only, e.g. AMR typing for *K. pneumoniae* species complex:

.. code-block:: Python

   kleborate -a *.fasta -o kleborate_results -m kpsc__amr --trim_headers

(A list of modules is available via ```kleborate --list_modules``` or `here <https://kleboratemodular.readthedocs.io/en/latest/modules.html>`_)


Run with preset modules for *K. oxytoca* species complex

.. code-block:: Python

   kleborate -a *.fasta -o kleborate_results -p kosc --trim_headers


Run with preset modules for *E. coli*, *Shigella* or other *Escherichia*, on gzipped assemblies:

.. code-block:: Python

   kleborate  -a *.fasta.gz -o kleborate_results -p escherichia --trim_headers


Check available modules, check version, print help:

.. code-block:: Python

   kleborate [--list_modules] [--version] [-h]



Output files for K. pneumoniae species complex (KpSC)
----------------------------------------------------

Output files printed to ``outdir/`` are tab-delimited (.txt) files, named in the format: 

    klebsiella_pneumo_complex_output.txt - Main Kleborate results

    klebsiella_pneumo_complex_hAMRonization_output.txt - Antimicrobial resistance results formatted according to the PHA4GE hAMRonization specification

    klebsiella_pneumo_complex_genotype_spec.txt – Genotype results formatted according to the PHA4GE genotype specification format

Columns included in each output file will depend on the modules that are run; essentially each module creates a set of results columns that are added to the output file for the relevant species/complex. By default, each column name is preprended with the name of the module that generated it. This can be turned off using ``--trim_headers`` when running kleborate, or these column headers can be stripped off later using the ``trim_headers.py`` helper script.


Output files for K. oxytoca species complex (KoSC)
----------------------------------------------------

Output files printed to ``outdir/`` are tab-delimited (.txt) files, named in the format:

    klebsiella_oxytoca_complex_output.txt - Main Kleborate results

    klebsiella_oxytoca_complex_hAMRonization_output.txt - AMRfinderPlus hamronization report 

    klebsiella_oxytoca_complex_genotype_spec.txt – Genotype results formatted according to the PHA4GE genotype specification format

    klebsiella_oxytoca_complex_amrfinder_output.txt - raw AMRfinderPlus report switched on using ``--save_raw_amrfinder`` option


Output files Escherichia
--------------------------

    escherichia_output.txt - Main Kleborate results

    escherichia_hAMRonization_output.txt  - AMRfinderPlus hamronization report

    escherichia_amrfinder_output.txt - raw AMRfinderPlus report switched on using ``--save_raw_amrfinder`` option


Parameters
----------

**Input/output:**

``-a ASSEMBLIES [ASSEMBLIES ...], --assemblies ASSEMBLIES [ASSEMBLIES ...]``
    FASTA file(s) for assemblies, optionally gzipped (.gz)

``-o OUTDIR, --outdir OUTDIR``
    Directory for storing output files (default: Kleborate_results)

``--trim_headers``
    Trim headers in the output files (switch on to remove module names from the column headers in the output files). Alternatively, users can trim the headers off later using this script: `trim_headers.py <https://github.com/klebgenomics/KleborateModular/blob/main/kleborate/shared/trim_headers.py>`_

``--no_hamronization``                    
    Disable generation of the hAMRonization output file (default: False)
    
``--no_genotype_spec``                   
    Disable generation of the genotype spec output file (default: False)

``--save_raw_amrfinder``
    Enable generation of the  raw AMRfinderPlus output file (default: False)

**Modules:**

``-p PRESET, --preset PRESET``         
    Module presets, choose from:

.. list-table::

   * - kpsc
     - *Klebsiella pneumoniae* species complex

   * - kpsc_all
     - *Klebsiella pneumoniae* species complex, including cgmlst

   * - kosc
     - *Klebsiella oxytoca* species complex
                                        
   * - escherichia 
     - *Escherichia* genus, including Shigella

``--list_modules``         
    Print a list of all available modules and then quit (default: False)

``-m MODULES, --modules MODULES``         
    Comma-delimited list of Kleborate modules to use

Module-specific parameters can be found `here <https://kleboratemodular.readthedocs.io/en/latest/modules.html>`_


**Help:**
     
``-h, --help``       
    Show a help message and exit

``--help_all``         
    Show a help message with all module options

``--version``         
    Show program's version number and exit





