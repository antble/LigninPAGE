Lignin reinforcement learning
=============================

Reinforcement learning (RL) trains the model so that each sampled batch
matches target lignin statistics, such as the S/G/H ratio, linkage
fractions, and molecular mass. Each run is set up in one TOML file. Files
for beech, birch, miscanthus, pine, poplar, and wheat straw are in
``configs/biomass-toml/``; copy the closest one and change the targets.

Models
------

``prior_file``
   The reference model. It stays fixed.

``agent_file``
   The model being trained, usually the transfer-learning model.

.. code-block:: toml

   [parameters]
   prior_file = "path/to/prior.model"
   agent_file = "path/to/TL_lignin_generator.model"

Both models must share the same vocabulary.

Population targets
------------------

The ``LigninPopulationTarget`` component measures each sampled batch and
rewards molecules that move the batch toward the targets. Targets can be set
for:

* S, G, and H unit fractions;
* beta-O-4, beta-5, beta-beta, 5-5, 4-O-5, beta-1, and alpha-O-4 linkage
  fractions;
* number-average and weight-average molecular mass; and
* branching index.

The header of each feedstock file gives the source of its target values.

The branching index is the fraction of monomers bonded to three or more
other monomers, as in LigninGraphs. Each aromatic ring with its side chain
is one monomer, and two monomers are connected when a carbon bond or an
ether oxygen joins them. The batch value is the mean over molecules.

For S/G/H composition, a molecule ``i`` is scored by how well it fills the
gap between the target and the current batch:

.. code-block:: text

   deficit = target_fraction - batch_fraction
   contribution_i = dot(molecule_fraction_i, deficit)
   score_i = clip(0.5 + contribution_i / (2 * tolerance), 0, 1)

Linkages, molecular mass, and branching are scored the same way, and the
terms are combined with their weights.

Main settings
-------------

The values below are those used in the feedstock files.

.. list-table::
   :header-rows: 1
   :widths: 28 18 54

   * - Setting
     - Example
     - Meaning
   * - ``batch_size``
     - ``128``
     - Molecules sampled and scored at each step.
   * - ``max_sequence_length``
     - ``3000``
     - Longest SMILES (in tokens) the model can write.
   * - ``learning_strategy.type``
     - ``dap``
     - RL update rule.
   * - ``sigma``
     - ``128``
     - Weight of the score in the update.
   * - ``rate``
     - ``0.0001``
     - Learning rate.
   * - ``max_steps``
     - ``1500``
     - Maximum number of steps in a stage.
   * - ``chkpt_file``
     - ``RL_Poplar.model``
     - Trained agent saved at the end of a stage.

Run
---

.. code-block:: console

   $ conda activate ligninpage
   $ lignin-generate -l rl.log configs/biomass-toml/RL_poplar.toml

The run writes:

* the trained agent of each stage (``chkpt_file``);
* one CSV per stage with the scores, ``<summary_csv_prefix>_<stage>.csv``;
* TensorBoard logs in ``tb_logdir``, if set; and
* the run settings in ``json_out_config``, if set.

To get the final population, sample from the trained agent with
``configs/sampling.toml`` (see :doc:`sampling`).

Next: :doc:`md_ready_assembly`.
