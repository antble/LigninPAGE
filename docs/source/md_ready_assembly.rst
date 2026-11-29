MD-ready assembly of the lignin library
=======================================

This stage converts a selected SMILES population into minimized individual
lignins, packs successful structures into one PSF/PDB system, and optionally
adds water. The included executable examples are
``examples/lignin_workflow.sh`` and ``examples/lignin_workflow.ipynb``.

External programs
-----------------

Activate the environment and configure the external executables:

.. code-block:: console

   $ conda activate reinventlignin
   $ export VMD_EXECUTABLE=/Applications/VMD2b1.app/Contents/MacOS/startup.command
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol

The LigninBuilder Tcl plugin must be visible to VMD. Configure it in VMD's Tcl
search path or pass ``--plugin-dir`` to ``lignin-to-3d``.

1. Convert and minimize the library
-----------------------------------

The converter accepts CSV or TSV input with a case-insensitive ``SMILES``
header. A ``.smi`` or ``.txt`` file may contain one SMILES per line with an
optional name.

.. code-block:: console

   $ lignin-to-3d \
       --input examples/Miscanthus_sample_10.csv \
       --output structures \
       --cores 1

For every input row, the converter:

#. validates the SMILES as one connected neutral C/H/O lignin-like molecule;
#. maps it to LigninBuilder residues, linkage patches, and endcaps;
#. creates ``lignin.psf`` and ``lignin.pdb`` with VMD/psfgen;
#. identifies missing CHARMM terms and writes ``extraparameters.prm``; and
#. runs NAMD minimization stages of 1000, 4000, and 5000 steps.

The minimized pair is written as:

.. code-block:: text

   structures/molecule_00001/minimization/lignin_min.psf
   structures/molecule_00001/minimization/lignin_min.pdb

``structures/conversion_results.csv`` records every source row, canonical SMILES,
S/G/H counts, molecular mass, status, and relative PSF/PDB paths. Failed rows
remain listed in this file and contain an ``error.log``. Use a new output
directory for each run.

To generate topology and coordinates without minimization:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output raw_structures --no-minimize

The standalone minimizer is useful when starting from an existing PSF/PDB:

.. code-block:: console

   $ lignin-minimize \
       --psf lignin.psf \
       --pdb lignin.pdb \
       --output minimized \
       --cores 1 \
       --steps 1000 4000 5000

2. Pack successful lignins
--------------------------

``lignin-package`` reads only rows marked ``status=ok`` and
``minimized=True`` in ``conversion_results.csv``. It uses the existing minimized
files directly, packs one copy of each with Packmol, and merges their PSFs
while preserving atom types and bonded terms.

.. code-block:: console

   $ lignin-package --input structures --output structures_packed

The packed directory contains:

.. code-block:: text

   structures_packed/
   |-- segments.csv
   |-- packmol.inp
   |-- packmol.log
   |-- packed_lignin.pdb
   `-- packed_lignin.psf

The default box estimate uses 10 Å padding and a 0.30 packing fraction. These
values produce an initial placement, not an equilibrated material density.
Standard PDB output is limited to 99,999 atoms at this packaging stage.

3. Solvate the packed system
----------------------------

The example workflow writes ``solvate.tcl`` inside the packed directory using
absolute input and output paths. This avoids dependence on the directory from
which VMD is launched. The generated script has this form:

.. code-block:: tcl

   cd {/absolute/path/to/structures_packed}

   package require solvate

   solvate {/absolute/path/to/structures_packed/packed_lignin.psf} {/absolute/path/to/structures_packed/packed_lignin.pdb} -t 15 -o {/absolute/path/to/structures_packed/lignin_water}

   quit

Run it with:

.. code-block:: console

   $ "$VMD_EXECUTABLE" -dispdev text \
       -e /absolute/path/to/structures_packed/solvate.tcl

VMD writes all requested artifacts into the packed directory:

.. code-block:: text

   solvate.tcl
   lignin_water.log
   lignin_water.pdb
   lignin_water.psf

The ``-t 15`` setting specifies 15 Å of padding around the solute bounds. It
does not specify lignin concentration or water count.

The independent ``lignin-solvate`` command instead requests an exact number of
TIP3 waters in a cubic Packmol box:

.. code-block:: console

   $ lignin-solvate \
       --psf lignin.psf \
       --pdb lignin.pdb \
       --output solvated \
       --num-waters 2000 \
       --box-size 50

Water is written in segments ``WT1``, ``WT2``, ... of at most 9,999 molecules
each, the limit of the PDB residue field. The whole solvated system must stay
within the 99,999-atom PDB limit (about 33,000 waters around a small solute).
Use VMD ``solvate`` or another large-system builder beyond that.
