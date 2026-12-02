Introduction
============

Purpose
-------

**LigninPAGE** (Lignin Population-Aware Generative Ensembles) provides one
workflow for generating lignin SMILES and preparing selected molecules for
molecular dynamics. It retains the standard REINVENT4 recurrent SMILES model
(Loeffler et al., *J. Cheminform.* 2024, 16, 20;
https://doi.org/10.1186/s13321-024-00812-5) and adds a batch-aware lignin
scoring component.

For the 3D conversion, we developed an automated workflow, the ``ligninpage``
Python package, that turns generated SMILES into MD-ready molecular systems.
For each SMILES, it checks that the molecule is a connected lignin (N
recognized S/G/H units joined by exactly N−1 recognized linkages), records the
canonical SMILES and monomer composition, and maps the monomer units,
interunit linkages, and end groups to the residue and patch definitions of
the CHARMM lignin force field (Vermaas et al., *Green Chem.* 2019, 21,
109–122; https://doi.org/10.1039/C8GC03209B). Topologies and initial
coordinates are then built and missing force-field terms identified with the
procedures of LigninBuilder (Vermaas et al., *ACS Sustainable Chem. Eng.*
2019, 7, 3443–3453; https://doi.org/10.1021/acssuschemeng.8b05665). On top of
these, the workflow adds direct processing of generated SMILES, automated
per-molecule construction and minimization, a record of successful and failed
conversions, and packing and solvation of the minimized molecules into one
simulation box.

The workflow has two deliberately separated stages: (a) generation and (b)
MD-ready assembly.

.. code-block:: text

   (a) Generation

   lignin SMILES dataset
          |
          v
   transfer learning --> sampling --> reinforcement learning
                                      |
                                      v
                                  SMILES CSV
                                      |
   (b) MD-ready assembly              |
                                      v
   topology + coordinates --> vacuum minimization --> packing --> solvation

In stage (a), transfer learning, sampling, and reinforcement learning operate
on molecular graphs represented as SMILES. Stage (b), the three-dimensional
conversion, is performed only after a population has been selected. This boundary matters because failed
conversions or selective filtering can change the S/G/H and linkage
distribution of an RL-generated population.

Names used by the project
-------------------------

LigninPAGE is the project name. The Python package is ``ligninpage``
(``import ligninpage``), and every command starts with ``lignin-``:

\(a) ``lignin-generate``
   Runs transfer learning, sampling, or reinforcement learning from a TOML
   configuration. It is the REINVENT runner, so the upstream ``reinvent``
   command does the same.

\(b) ``lignin-to-3d``, ``lignin-minimize``, ``lignin-package``, ``lignin-pack-fast``, ``lignin-solvate``
   Build, minimize, pack, and solvate structures (see :doc:`md_ready_assembly`).

Installation
------------

Run the following commands from the repository root:

.. code-block:: console

   $ conda env create -f environment.yml
   $ conda activate ligninpage

Install the project using ``pyproject.toml``:

.. code-block:: console

   $ python -m pip install .

The environment installs the project with its ``topology`` extra, including
ParmEd. Verify the installed commands with:

.. code-block:: console

   $ lignin-generate --help
   $ lignin-to-3d --help
   $ lignin-minimize --help
   $ lignin-package --help
   $ lignin-solvate --help

The MD preparation stages also require external programs:

* VMD with the LigninBuilder Tcl plugin for template coordinates and PSF
  generation
* NAMD for vacuum minimization
* Packmol only for ``lignin-solvate``, which places a fixed number of water
  molecules; packing the lignins needs no external program

The example scripts use these environment variables:

.. code-block:: console

   $ export VMD_EXECUTABLE=/path/to/vmd
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol   # only for lignin-solvate

Quick start
-----------

The generation sequence is:

.. code-block:: console

   $ lignin-generate -l tl.log configs/transfer_learning.toml
   $ lignin-generate -l sampling.log configs/sampling.toml
   $ lignin-generate -l rl.log path/to/rl_config.toml

Before running, set the model and data paths in each TOML file. Then build
3D structures from a generated CSV that has a ``SMILES`` column:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output structures
   $ lignin-package --input structures --output structures_packed

The complete executable example is the notebook
``examples/lignin_workflow.ipynb``, which uses the included Miscanthus CSV.

Continue with :doc:`transfer_learning`, :doc:`sampling`,
:doc:`reinforcement_learning`, and :doc:`md_ready_assembly`.
