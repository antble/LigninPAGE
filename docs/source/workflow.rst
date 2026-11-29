Automated workflow (Nextflow)
=============================

``workflow/main.nf`` chains the command-line tools into one Nextflow pipeline.
It starts either from a SMILES file or from a REINVENT model, and ends with a
packed and solvated PSF/PDB system.

.. code-block:: text

   --model  RL_Miscanthus.model --> SAMPLE --+
                                             |
   --smiles sampling.csv --------------------+--> SPLIT --> CONVERT (one task per chunk)
                                                               |
                                                             MERGE --> PACKAGE --> SOLVATE

========  ==========================  ============================================
Step      Command                     Output in ``--outdir``
========  ==========================  ============================================
SAMPLE    ``reinvent``                ``sampling.csv``, ``sampling.toml``, log
SPLIT     ``lignin_nf.py split``      chunks of ``--chunk_size`` SMILES
CONVERT   ``lignin-to-3d``            one conversion directory per chunk
MERGE     ``lignin_nf.py merge``      ``structures/`` with ``conversion_results.csv``
PACKAGE   ``lignin-package``          ``packed/`` with ``segments.csv``
SOLVATE   ``lignin-solvate``          ``solvated/``
========  ==========================  ============================================

MERGE renumbers the molecules in input order and maps ``source_row`` back to the
row of the original file, so ``structures/`` looks the same as the output of a
single ``lignin-to-3d`` run. Molecules that fail conversion stay in
``conversion_results.csv`` with their error and do not stop the workflow; the
workflow stops only if no molecule converts. ``pipeline_info/`` contains the
task graph, a timeline, a resource report and a trace table for the run.

Installation
------------

Nextflow needs Java 17 or newer. Installing it in its own conda environment
brings a suitable Java:

.. code-block:: console

   $ conda create -n nextflow -c conda-forge -c bioconda nextflow

VMD with LigninBuilder, NAMD and Packmol must be available as for the
command-line tools.

Running locally
---------------

Activate the reinvent-lignin environment and stack the Nextflow environment
on top of it. The tasks then find ``lignin-to-3d`` and the other commands,
and Nextflow finds its Java:

.. code-block:: console

   $ conda activate reinvent-lignin
   $ conda activate --stack nextflow
   $ nextflow run workflow/main.nf -profile local \
       --smiles examples/Miscanthus_sample_10.csv --outdir results

To start from a model instead:

.. code-block:: console

   $ nextflow run workflow/main.nf -profile local \
       --model "configs/biomass/RL models/RL_Miscanthus.model" \
       --num_smiles 100 --outdir results_miscanthus

Add ``-resume`` to continue an interrupted run; finished tasks are reused.
Parameters and defaults are listed in ``workflow/nextflow.config``. The most
useful ones are:

``--chunk_size``
   SMILES per conversion task (default 50). Smaller chunks spread the work
   over more tasks.
``--limit``
   Convert only the first N SMILES.
``--minimization_steps``
   NAMD minimization stages, e.g. ``'1000 4000 5000'``.
``--package false`` / ``--solvate false``
   Stop after conversion or after packing.
``--water_padding``, ``--box_size``, ``--num_waters``
   The box edge and water count are estimated from the packed system with a
   ``--water_padding`` margin (default 10 Å), assuming 0.0334 waters per Å³
   and a lignin density of 1.3 g/cm³ for the solute volume. Give
   ``--box_size`` and ``--num_waters`` to set them directly.

Running on a Slurm cluster
--------------------------

The ``slurm`` profile submits each task as a Slurm job. Load site modules
before every task with ``--modules`` and activate the Python environment with
``--conda_env``:

.. code-block:: console

   $ nextflow run workflow/main.nf -profile slurm \
       --smiles sampling.csv --chunk_size 20 --cores 4 \
       --slurm_account naiss2026-x-xx --slurm_queue shared --convert_time 8h \
       --modules 'module load PDC vmd namd packmol' \
       --conda_env /path/to/envs/reinvent-lignin \
       --outdir results

Run Nextflow itself from a login node inside ``screen`` or ``tmux``, or submit
it as a small long-running job, because it must stay alive while the tasks
run.

Limitations
-----------

PSF/PDB output is limited to 99,999 atoms. ``lignin-solvate`` splits the
water into segments of at most 9,999 molecules, so the atom limit is the one
that applies: about 33,000 waters, or a box of roughly 95 Å at the default
density. Larger systems stop at SOLVATE with a message; run with
``--solvate false`` and solvate ``packed/`` separately, e.g. with VMD
``solvate``.

The packed and solvated systems are not minimized. Minimize and equilibrate
them before production MD.
