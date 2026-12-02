MD-ready assembly of the lignin library
=======================================

This stage converts a selected SMILES population into minimized individual
lignins, packs the successful structures into one box, and adds water.
The structure construction builds on the procedures of LigninBuilder (Vermaas et al., *ACS Sustainable Chem. Eng.* 2019, 7, 3443–3453;
https://doi.org/10.1021/acssuschemeng.8b05665). The
included executable example is ``examples/lignin_workflow.ipynb``.

.. code-block:: text

   SMILES --> lignin-to-3d -----------------> lignin-package -----> solvate
              (build, ring-penetration         (random insertion,    (VMD solvate or
               removal, minimization;           merged PSF/PDB)      lignin-solvate)
               many molecules in parallel)

.. figure:: _static/lignin_library_npt.png
   :width: 80%
   :align: center
   :alt: Packed Miscanthus lignin library in water after NPT simulation

   A packed and solvated library of about 1,000 generated Miscanthus lignins
   after NPT simulation in NAMD, rendered in VMD (water hidden). Units are
   coloured by type: G (guaiacyl) green, S (syringyl) yellow, H
   (p-hydroxyphenyl) red.

External programs
-----------------

Activate the environment and configure the external executables:

.. code-block:: console

   $ conda activate ligninpage
   $ export VMD_EXECUTABLE=/path/to/vmd
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol   # only for lignin-solvate

VMD and NAMD are always needed. Packmol is needed only by ``lignin-solvate``,
which places a fixed number of water molecules; packing the lignins needs no
external program. The LigninBuilder Tcl plugin must be visible to VMD. Configure it in VMD's Tcl
search path or pass ``--plugin-dir`` to ``lignin-to-3d``. Ring-penetration
removal also uses VMD's ``mdff`` package, which is included with VMD.

1. Convert and minimize the library
-----------------------------------

The converter accepts CSV or TSV input with a case-insensitive ``SMILES``
header. A ``.smi`` or ``.txt`` file may contain one SMILES per line with an
optional name.

.. code-block:: console

   $ lignin-to-3d \
       --input examples/Miscanthus_sample_10.csv \
       --output structures \
       --workers 8 \
       --cores 1

For every input row, the converter:

#. validates the SMILES as one connected neutral C/H/O lignin-like molecule;
#. maps it to LigninBuilder residues, linkage patches, and endcaps;
#. creates ``lignin.psf`` and ``lignin.pdb`` with VMD/psfgen;
#. identifies missing CHARMM terms and writes ``extraparameters.prm``;
#. removes ring penetrations (see below);
#. runs a NAMD minimization of 10000 steps; and
#. rejects the structure if any bond is still longer than 1.65 Å.

Building molecules in parallel
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``--workers`` sets how many molecules are built at the same time, and
``--cores`` sets how many NAMD threads each molecule uses. A single lignin
minimizes fastest on one core, so spread a batch over the machine with
``--workers`` equal to the number of available cores and ``--cores 1``. Each
molecule runs in its own folder, and almost all of its time is spent in the
VMD and NAMD subprocesses, so the workers run truly in parallel. Results are
written to ``conversion_results.csv`` in input order whatever order the
molecules finish in.

The same options are available from Python:

.. code-block:: python

   from ligninpage.convert import convert_batch

   convert_batch("Miscanthus_sample_1000.csv", "structures",
                 workers=8, cores=1)

For example, a library of 1,000 Miscanthus SMILES was built with
``workers=8``; 997 structures converted and minimized, and the three failures
were invalid SMILES or an inconsistent linkage count.

Ring-penetration removal
~~~~~~~~~~~~~~~~~~~~~~~~

LigninBuilder places residues from templates, and in large or branched
lignins this can thread a bond through an aromatic ring. An ordinary
minimization cannot undo this: it stretches the bond instead of pulling it
out of the ring. Before the standard minimization, each structure therefore
goes through the ring-penetration procedure of LigninBuilder's
``minimizestructures`` (Vermaas et al., *ACS Sustainable Chem. Eng.* 2019, 7,
3443–3453):

#. The structure is minimized for 500 steps.
#. Every residue containing a bond longer than 1.65 Å is flagged.
#. In the next 500-step pass the flagged residues interact at 2 % strength
   (alchemical λ = 0.02), so they can pass through the ring, and a grid force
   computed from the flagged atoms pushes them apart. A collective-variable
   wall keeps neighbouring atoms from closing in on them.
#. Passes repeat until one pass at full strength leaves no long bond, for at
   most 100 passes (``--ring-passes`` in ``lignin-minimize``; ``0`` skips the
   step).

Output
~~~~~~

The minimized pair is written as:

.. code-block:: text

   structures/molecule_1/minimization/lignin_min.psf
   structures/molecule_1/minimization/lignin_min.pdb

``structures/conversion_results.csv`` records every source row, canonical
SMILES, S/G/H counts, molecular mass, status, relative PSF/PDB paths, the
number of ring-penetration passes (``ring_passes``) and the longest bond after
minimization (``max_bond_A``). Failed rows remain listed in this file and
contain an ``error.log``. ``structures/run.json`` records the settings,
including ``workers`` and ``cores``. Use a new output directory for each run.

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
       --steps 10000 \
       --ring-passes 100

2. Pack the minimized lignins
-----------------------------

``lignin-package`` reads only rows marked ``status=ok`` and
``minimized=True`` in ``conversion_results.csv``, packs one copy of each
minimized lignin into a cubic box, and merges their PSFs while preserving atom
types and bonded terms. Each molecule gets its own segment in both the PSF and
the PDB, so VMD can pair the two files.

Molecule folders are numbered without padding (``molecule_1``,
``molecule_2``, ...), so there is no limit on their number. Molecules are
packed and merged in the order of ``conversion_results.csv``, not in
alphabetical folder order (where ``molecule_10`` would come before
``molecule_2``), so the PSF and PDB always list them in the same order. Failed
rows are skipped, so segment ``Ln`` is the n-th packed molecule;
``segments.csv`` maps each segment to its molecule folder.

.. code-block:: console

   $ lignin-package --input structures --output structures_packed

The same from Python:

.. code-block:: python

   from ligninpage.packager import package_lignins

   package_lignins("structures", "structures_packed")

The packed directory contains:

.. code-block:: text

   structures_packed/
   |-- segments.csv           molecule, source row, SMILES and segment ID
   |-- packed_lignin.pdb
   `-- packed_lignin.psf

Packing method
~~~~~~~~~~~~~~

Molecules are packed by rigid random insertion, which needs no external
program and has no system-size limit. The minimized molecules keep their
geometry and are placed largest first. Each trial gives the molecule a
uniformly random rotation and a uniformly random position inside the
placement region (the box minus the padding). A placement is accepted only if
every atom is at least ``--tolerance`` (2.0 Å) from all atoms already placed;
otherwise a new placement is drawn, up to ``--max-attempts`` (10,000) per
molecule. Distances are checked with SciPy k-d trees. The seed (``--seed``,
42 by default) is fixed, so the same input and seed give the same box.

The box is cubic. The molecules' bounding boxes (at least 5 Å per side) fill
``--packing-fraction`` (0.30) of the placement region, which is also at least
as long as the largest molecule, and ``--padding`` (10 Å) is added on each
face. These values give an initial placement, not an equilibrated material
density. If a molecule cannot be placed, the error asks for a lower packing
fraction.

For the 997-lignin Miscanthus library, every molecule was placed in about 2 s
(1.5 attempts per molecule) in a 355.0 Å box with 176,509 atoms; checking the
merged PSF/PDB pair adds about 30 s.

Segment IDs are ``L1``, ``L2``, ... for up to 999 molecules. Larger systems
use three base-36 digits (``L001`` ... ``LZZZ``) so that every ID fits the
four-character PDB segment field; ``segments.csv`` maps each ID back to its
molecule. Atom serial numbers above 99,999 are written in hexadecimal, which
VMD and ParmEd read.

Packing a folder of PDBs
~~~~~~~~~~~~~~~~~~~~~~~~

The packer is also available on its own for a folder of single-molecule
PDBs. It writes a packed PDB but no PSF:

.. code-block:: console

   $ lignin-pack-fast combined_lignin -o packed_lignin.pdb

.. code-block:: python

   from ligninpage.fast_pack import pack_lignins, pack_pdb_files

   pack_lignins("combined_lignin", "packed_lignin.pdb")    # every lignin*.pdb, sorted
   pack_pdb_files(["a.pdb", "b.pdb"], "packed_lignin.pdb")  # files in the order given

3. Solvate the packed system
----------------------------

The example notebook writes ``solvate.tcl`` inside the packed directory using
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
does not specify lignin concentration or water count. VMD ``solvate`` has no
PDB atom limit; for the 997-lignin box from ``lignin-package`` it added
1,475,247 TIP3P waters in about a minute, giving 4,602,250 atoms.

The independent ``lignin-solvate`` command instead requests an exact number of
TIP3 waters in a cubic Packmol box:

.. code-block:: console

   $ lignin-solvate \
       --psf lignin.psf \
       --pdb lignin.pdb \
       --output solvated \
       --num-waters 2000 \
       --box-size 50

``lignin-solvate`` is meant for small systems, such as a single lignin in
water. The PDB format allows at most 99,999 atoms, so the solvated system can
hold about 33,000 waters at most. Water is split into segments ``WT1``,
``WT2``, ... of up to 9,999 molecules, because residue numbers have only four
digits. For large systems such as a packed library, use VMD ``solvate`` as
above.
