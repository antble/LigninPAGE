Introduction
============

Purpose
-------

**LigninPAGE** (Lignin Population-Aware Generative Ensembles) generates lignin
SMILES and prepares them for molecular dynamics. Generation uses the REINVENT4
recurrent SMILES model (Loeffler et al., *J. Cheminform.* 2024, 16, 20;
https://doi.org/10.1186/s13321-024-00812-5) with a new scoring component that
steers a whole batch of molecules toward target lignin statistics.

For the 3D conversion, we developed an automated workflow, the ``ligninpage``
Python package, that turns generated SMILES into MD-ready systems. For each
SMILES, it checks that the molecule is a connected lignin (N S/G/H units
joined by N−1 linkages), records the canonical SMILES and monomer
composition, and maps the units, linkages, and end groups to the residues and
patches of the CHARMM lignin force field (Vermaas et al., *Green Chem.* 2019,
21, 109–122; https://doi.org/10.1039/C8GC03209B). Topologies, initial
coordinates, and missing force-field terms are then built with the
procedures of LigninBuilder (Vermaas et al., *ACS Sustainable Chem. Eng.*
2019, 7, 3443–3453; https://doi.org/10.1021/acssuschemeng.8b05665). The
workflow then minimizes each molecule, records which conversions succeeded,
and packs and solvates the molecules into one simulation box.

The workflow has two stages: (a) generation and (b) MD-ready assembly.

.. code-block:: text

   (a) Generation

   lignin SMILES dataset
          |
          v
   prior training --> sampling --> reinforcement learning
                                      |
                                      v
                                  SMILES CSV
                                      |
   (b) MD-ready assembly              |
                                      v
   topology + coordinates --> vacuum minimization --> packing --> solvation

Package and commands
--------------------

The Python package is ``ligninpage`` (``import ligninpage``), and every
command starts with ``lignin-``:

\(a) ``lignin-generate``
   Trains the generative prior, samples, or runs reinforcement learning from a TOML
   file.

\(b) ``lignin-to-3d``, ``lignin-minimize``, ``lignin-package``, ``lignin-pack-fast``, ``lignin-solvate``
   Build, minimize, pack, and solvate structures (see :doc:`md_ready_assembly`).

Installation
------------

From the repository root:

.. code-block:: console

   $ conda env create -f environment.yml
   $ conda activate ligninpage

This installs LigninPAGE and its Python dependencies. Check the commands with:

.. code-block:: console

   $ lignin-generate --help
   $ lignin-to-3d --help

Building structures also uses three external programs:

* VMD with the LigninBuilder plugin, to build topology and coordinates;
* NAMD, to minimize the structures; and
* Packmol, for ``lignin-solvate`` only.

Tell LigninPAGE where they are:

.. code-block:: console

   $ export VMD_EXECUTABLE=/path/to/vmd
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol

Quick start
-----------

Set the model and data paths in each TOML file, then generate lignins:

.. code-block:: console

   $ lignin-generate -l prior.log configs/train_prior.toml
   $ lignin-generate -l sampling.log configs/sampling.toml
   $ lignin-generate -l rl.log path/to/rl_config.toml

Build 3D structures from a CSV with a ``SMILES`` column and pack them into
one box:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output structures
   $ lignin-package --input structures --output structures_packed

A complete example is the notebook ``examples/lignin_workflow.ipynb``, which
uses the included Miscanthus CSV.
