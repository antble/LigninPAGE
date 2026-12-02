Lignin reinforcement learning
==============================

The staged reinforcement-learning workflow optimizes sampled populations
toward specified lignin descriptors. Each run is defined by one TOML file.
Configurations for several feedstocks (beech, birch, miscanthus, pine, poplar,
and wheat straw) are in ``configs/biomass-toml/``; copy the closest one and
adapt it.

Model roles
-----------

The configuration uses two checkpoints:

``prior_file``
   A fixed standard REINVENT prior used as the reference distribution.

``agent_file``
   The trainable model, normally the output of lignin transfer learning.

Set both paths in the ``[parameters]`` section:

.. code-block:: toml

   [parameters]
   prior_file = "path/to/prior.model"
   agent_file = "path/to/TL_lignin_generator.model"

Both must use the standard REINVENT model type and compatible vocabularies.

Population targets
------------------

``LigninPopulationTarget`` measures each sampled batch and rewards molecules
according to whether they move the batch toward the configured targets. The
same molecule may therefore receive different scores in different batches.
Score caching is disabled for this component.

Targets can be set for:

* S, G, and H aromatic-unit fractions;
* beta-O-4, beta-5, beta-beta, 5-5, 4-O-5, beta-1, and alpha-O-4 linkage
  fractions;
* number-average and weight-average molecular mass; and
* branching index.

Set the values for the feedstock, fractionation, pretreatment, or model
population being studied. The feedstock configurations give the source of
their target values in the file header.
Targets must use the same operational definitions as the scoring component.

The branching index is the fraction of monomers bonded to three or more
other monomers, the same definition as in LigninGraphs. The scorer rebuilds
the monomer graph from the SMILES: each aromatic ring and its side chain is
one monomer, and two monomers are connected when a carbon bond or an ether
oxygen joins them. Beta-1 acceptor units are included, also in the
dearomatized form that LigninGraphs produces. The batch value is the mean
over molecules. Monomers that the scorer does not recognize in the SMILES
are left out of the graph.

The H/G/S composition contribution is based on the difference between target
and batch fractions. For molecule ``i``:

.. code-block:: text

   deficit = target_fraction - batch_fraction
   contribution_i = dot(molecule_fraction_i, deficit)
   score_i = clip(0.5 + contribution_i / (2 * tolerance), 0, 1)

Linkage composition uses the same directional idea. Molecular-mass and
branching terms reward structures that move their batch statistics toward the
corresponding targets. Enabled contributions are combined using their
configured weights.

Training controls
-----------------

Important settings include (example values are those used in the feedstock
configurations):

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Setting
     - Example
     - Meaning
   * - ``batch_size``
     - ``128``
     - Population measured and updated at each RL step.
   * - ``max_sequence_length``
     - ``3000``
     - Maximum generated token count.
   * - ``learning_strategy.type``
     - ``dap``
     - Difference between augmented and agent likelihood training strategy.
   * - ``sigma``
     - ``128``
     - Strength of the score contribution to augmented likelihood.
   * - ``rate``
     - ``0.0001``
     - Agent learning rate.
   * - ``max_steps``
     - ``1500``
     - Maximum updates in a stage.
   * - ``chkpt_file``
     - ``RL_Poplar.model``
     - Agent checkpoint written at the end of a stage.


Run reinforcement learning
--------------------------

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l rl.log path/to/rl_config.toml

for example ``configs/biomass-toml/RL_poplar.toml``. The run writes the
following files, named by settings in the configuration:

* the agent checkpoint of each stage (``chkpt_file``);
* one CSV summary per stage, ``<summary_csv_prefix>_<stage>.csv``
  (the prefix defaults to ``summary``);
* TensorBoard data in ``tb_logdir``, if set; and
* the resolved configuration as JSON in ``json_out_config``, if set.

Validation and sampling
------------------------

Track validity, diversity, component scores, and the measured batch
descriptors throughout training. Sample a final fixed population from the
saved RL agent using ``configs/sampling.toml``.


Continue with :doc:`md_ready_assembly` after choosing the library that will be
converted.
