Lignin reinforcement learning
==============================

The staged reinforcement-learning workflow optimizes sampled populations
toward specified lignin descriptors. The example configuration is
``configs/lignin_population_rl.toml``.

Model roles
-----------

The configuration uses two checkpoints:

``prior_file``
   A fixed standard REINVENT prior used as the reference distribution.

``agent_file``
   The trainable model, normally the output of lignin transfer learning.

The default paths are:

.. code-block:: toml

   [parameters]
   prior_file = "configs/priors/reinvent.prior"
   agent_file = "TL_lignin_generator.model"

Both must use the standard REINVENT model type and compatible vocabularies.

Population targets
------------------

``LigninPopulationTarget`` measures each sampled batch and rewards molecules
according to whether they move the batch toward the configured targets. The
same molecule may therefore receive different scores in different batches.
Score caching is disabled for this component.

The supplied TOML demonstrates targets for:

* S, G, and H aromatic-unit fractions;
* beta-O-4, beta-5, beta-beta, 5-5, 4-O-5, beta-1, and alpha-O-4 linkage
  fractions;
* number-average and weight-average molecular mass; and
* branching index.

The example values are placeholders. Replace them with values appropriate for
the feedstock, fractionation, pretreatment, or model population being studied.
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

Important settings include:

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Setting
     - Default
     - Meaning
   * - ``batch_size``
     - ``128``
     - Population measured and updated at each RL step.
   * - ``max_sequence_length``
     - ``512``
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
     - ``500``
     - Maximum updates in the example stage.
   * - ``chkpt_file``
     - ``RL_lignin_population.model``
     - Output agent checkpoint.


Run reinforcement learning
--------------------------

.. code-block:: console

   $ conda activate reinventlignin
   $ reinvent-lignin -l rl.log configs/lignin_population_rl.toml

The default run writes the agent checkpoint, CSV summaries with the
``RL_lignin_population`` prefix, TensorBoard data under
``tb_RL_lignin_population``, and the resolved JSON configuration.

Validation and sampling
------------------------

Track validity, diversity, prior-to-agent likelihood drift, component scores,
and the measured batch descriptors throughout training. Sample a final fixed 
population from the saved RL agent using``configs/sampling.toml``. 


Continue with :doc:`md_ready_assembly` after choosing the library that will be
converted.
