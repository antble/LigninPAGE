MD-ready assembly of the lignin library
=======================================

This stage builds a minimized 3D structure for each SMILES, packs the
structures into one box, and adds water. The construction builds on the
procedures of LigninBuilder (Vermaas et al., *ACS Sustainable Chem. Eng.*
2019, 7, 3443–3453; https://doi.org/10.1021/acssuschemeng.8b05665). A full
example is ``examples/lignin_workflow.ipynb``.

.. code-block:: text

   SMILES --> lignin-to-3d -----------------> lignin-package -----> solvate
              (build, fix ring                 (random insertion,    (VMD solvate or
               penetrations, minimize)          one PSF/PDB)          lignin-solvate)

.. figure:: _static/lignin_library_npt.png
   :width: 80%
   :align: center
   :alt: Packed Miscanthus lignin library in water after NPT simulation

   About 1,000 generated Miscanthus lignins, packed, solvated, and simulated
   (NPT) in NAMD, shown in VMD with water hidden. G units are green, S units
   yellow, and H units red.

Setup
-----

.. code-block:: console

   $ conda activate ligninpage
   $ export VMD_EXECUTABLE=/path/to/vmd
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol   # only for lignin-solvate

VMD needs the LigninBuilder plugin. Add it to VMD's Tcl search path or pass
``--plugin-dir`` to ``lignin-to-3d``.

1. Build and minimize
---------------------

The input is a CSV or TSV file with a ``SMILES`` column, or a ``.smi`` file
with one SMILES per line.

.. code-block:: console

   $ lignin-to-3d \
       --input examples/Miscanthus_sample_10.csv \
       --output structures \
       --workers 8 \
       --cores 1

For each SMILES, ``lignin-to-3d``:

#. checks that it is one connected lignin made of C, H, and O;
#. maps it to LigninBuilder residues, linkage patches, and end groups;
#. builds ``lignin.psf`` and ``lignin.pdb`` with VMD;
#. writes the missing CHARMM terms to ``extraparameters.prm``;
#. removes ring penetrations (see below);
#. minimizes the structure in NAMD for 10000 steps; and
#. accepts it when every bond is shorter than 1.65 Å.

Parallel runs
~~~~~~~~~~~~~

``--workers`` is the number of molecules built at the same time, and
``--cores`` is the number of NAMD threads per molecule. One core per
molecule is fastest, so set ``--workers`` to the number of cores and
``--cores 1``.

From Python:

.. code-block:: python

   from ligninpage.convert import convert_batch

   convert_batch("Miscanthus_sample_1000.csv", "structures",
                 workers=8, cores=1)

For a library of 1,000 Miscanthus SMILES, 997 structures were built and
minimized.

Ring penetrations
~~~~~~~~~~~~~~~~~

In large or branched lignins, a bond can end up threaded through an
aromatic ring. Each structure is fixed with the method of LigninBuilder's
``minimizestructures`` before the main minimization:

#. Minimize for 500 steps.
#. Mark every residue with a bond longer than 1.65 Å.
#. Minimize again with the marked residues at 2 % interaction strength, so
   they can pass through the ring, while a grid force pushes them apart.
#. Repeat until no long bond is left, up to 100 times (``--ring-passes``).

Output
~~~~~~

Each minimized structure is written to:

.. code-block:: text

   structures/molecule_1/minimization/lignin_min.psf
   structures/molecule_1/minimization/lignin_min.pdb

``structures/conversion_results.csv`` lists every input row with its
canonical SMILES, S/G/H counts, molecular mass, status, file paths, number
of ring passes, and longest bond. ``structures/run.json`` stores the
settings. Use a new output folder for each run.

To build structures without minimizing them:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output raw_structures --no-minimize

To minimize an existing PSF/PDB:

.. code-block:: console

   $ lignin-minimize \
       --psf lignin.psf \
       --pdb lignin.pdb \
       --output minimized \
       --cores 1 \
       --steps 10000 \
       --ring-passes 100

2. Pack the lignins
-------------------

``lignin-package`` takes every minimized molecule in
``conversion_results.csv``, places one copy of each in a cubic box, and
writes one PSF/PDB pair. Each molecule gets its own segment (``L1``,
``L2``, ...), and ``segments.csv`` maps segments to molecule folders.

.. code-block:: console

   $ lignin-package --input structures --output structures_packed

From Python:

.. code-block:: python

   from ligninpage.packager import package_lignins

   package_lignins("structures", "structures_packed")

Output:

.. code-block:: text

   structures_packed/
   |-- segments.csv           molecule, source row, SMILES and segment ID
   |-- packed_lignin.pdb
   `-- packed_lignin.psf

How packing works
~~~~~~~~~~~~~~~~~

Molecules are placed one by one, largest first, each with a random rotation
and position. A placement is kept when every atom is at least
``--tolerance`` (2.0 Å) from the atoms already placed; otherwise a new one is
tried, up to ``--max-attempts`` (10,000) times. The box size follows from
``--packing-fraction`` (0.30) and ``--padding`` (10 Å). The same input and
``--seed`` (42) always give the same box.

The 997-lignin Miscanthus library was packed in about 2 s into a 355 Å box
with 176,509 atoms.

Systems with more than 999 molecules use base-36 segment IDs (``L001`` ...
``LZZZ``), and atom numbers above 99,999 are written in hexadecimal; VMD and
ParmEd read both.

Packing a folder of PDBs
~~~~~~~~~~~~~~~~~~~~~~~~

``lignin-pack-fast`` packs a folder of single-molecule PDBs into one PDB:

.. code-block:: console

   $ lignin-pack-fast combined_lignin -o packed_lignin.pdb

.. code-block:: python

   from ligninpage.fast_pack import pack_lignins, pack_pdb_files

   pack_lignins("combined_lignin", "packed_lignin.pdb")    # every lignin*.pdb, sorted
   pack_pdb_files(["a.pdb", "b.pdb"], "packed_lignin.pdb")  # files in the order given

3. Add water
------------

For large systems, use VMD ``solvate``. The example notebook writes this
``solvate.tcl`` in the packed folder:

.. code-block:: tcl

   cd {/absolute/path/to/structures_packed}

   package require solvate

   solvate {/absolute/path/to/structures_packed/packed_lignin.psf} {/absolute/path/to/structures_packed/packed_lignin.pdb} -t 15 -o {/absolute/path/to/structures_packed/lignin_water}

   quit

Run it with:

.. code-block:: console

   $ "$VMD_EXECUTABLE" -dispdev text \
       -e /absolute/path/to/structures_packed/solvate.tcl

This writes ``lignin_water.psf`` and ``lignin_water.pdb``. ``-t 15`` adds
15 Å of water around the lignins. For the 997-lignin box, VMD added
1,475,247 water molecules in about a minute (4,602,250 atoms in total).

For small systems, such as a single lignin, ``lignin-solvate`` adds an exact
number of water molecules in a cubic box with Packmol:

.. code-block:: console

   $ lignin-solvate \
       --psf lignin.psf \
       --pdb lignin.pdb \
       --output solvated \
       --num-waters 2000 \
       --box-size 50
