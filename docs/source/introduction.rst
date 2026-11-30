Introduction
============

Purpose
-------

``reinvent-lignin`` provides one workflow for generating lignin SMILES and
preparing selected molecules for molecular dynamics. It retains the standard
REINVENT4 recurrent SMILES model and adds a batch-aware lignin scoring
component. The ``reinvent_ligningen`` package then converts generated SMILES into
CHARMM PSF/PDB structures using the LigninBuilder topology templates.

The stages are deliberately separated:

.. code-block:: text

   lignin SMILES dataset
          |
          v
   transfer learning --> sampling --> reinforcement learning
                                      |
                                      v
                                  SMILES CSV
                                      |
                                      v
   topology + coordinates --> vacuum minimization --> packing --> solvation

Transfer learning, sampling, and reinforcement learning operate on molecular
graphs represented as SMILES. Three-dimensional conversion is performed only
after a population has been selected. This boundary matters because failed
conversions or selective filtering can change the S/G/H and linkage
distribution of an RL-generated population.

Names used by the project
-------------------------

The following similar names refer to different things:

``reinvent-lignin``
   The command that runs transfer learning, sampling, or reinforcement
   learning from a TOML configuration.

``reinvent_ligningen``
   The Python package containing conversion, minimization, packaging, and
   solvation utilities.

Installation
------------

Run the following commands from the repository root:

.. code-block:: console

   $ conda env create -f environment.yml
   $ conda activate reinventlignin

Install the project using ``pyproject.toml``:

.. code-block:: console

   $ python -m pip install .

The environment installs the project with its ``topology`` extra, including
ParmEd. Verify the installed commands with:

.. code-block:: console

   $ reinvent-lignin --help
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

   $ export VMD_EXECUTABLE=/Applications/VMD2b1.app/Contents/MacOS/startup.command
   $ export NAMD_EXECUTABLE=/path/to/namd3
   $ export PACKMOL_EXECUTABLE=/path/to/packmol   # only for lignin-solvate

Model files and research datasets are not bundled. Supply a compatible
standard REINVENT checkpoint and a lignin training set before running the
generation stages.

Quick start
-----------

The generation sequence is:

.. code-block:: console

   $ reinvent-lignin -l tl.log configs/transfer_learning.toml
   $ reinvent-lignin -l sampling.log configs/sampling.toml
   $ reinvent-lignin -l rl.log configs/lignin_population_rl.toml

Each TOML file must point to the intended input model and dataset. Continue
with the MD preparation sequence using a generated CSV containing a ``SMILES``
column:

.. code-block:: console

   $ lignin-to-3d --input sampling.csv --output structures
   $ lignin-package --input structures --output structures_packed

The complete executable example is the notebook
``examples/lignin_workflow.ipynb``, which uses the included Miscanthus CSV.

Build the documentation
-----------------------

Build the HTML pages from the repository root with:

.. code-block:: console

   $ python -m sphinx -W --keep-going -b html docs/source docs/build/html

Install ``sphinx-rtd-theme`` to render with the Read the Docs theme. The
configuration falls back to Alabaster when that optional theme is unavailable.
The generated landing page is ``docs/build/html/index.html``.

Scientific scope
----------------

The H/G/S classifier is a graph-based operational definition based on methoxy
substitution around oxygen-substituted aromatic rings. Linkage counts are
SMARTS-based. These descriptors support consistent generation and scoring,
but they do not replace experimental lignin characterization.

The structure builder supports only chemistry represented by the retained
LigninBuilder residues, linkage patches, and endcaps. Missing CHARMM terms are
filled from approximate analogues and must be reviewed before production MD.
Generated solvated systems still require equilibration and validation.

Continue with :doc:`transfer_learning`, :doc:`sampling`,
:doc:`reinforcement_learning`, and :doc:`md_ready_assembly`.
