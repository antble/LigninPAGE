# LigninPAGE

**Lignin Population-Aware Generative Ensembles**

Generate lignin populations that match experimental statistics, then turn them into MD-ready molecular systems.

**Documentation:** [antble.github.io/LigninPAGE](https://antble.github.io/LigninPAGE/): installation, training the generative prior, sampling, population-aware RL and MD-ready assembly.

```text
(a) Generation                          (b) MD-ready assembly

lignin SMILES                           SMILES CSV
     |                                       |
prior training                          lignin-to-3d (topology, coordinates,
     |                                       |        minimization)
sampling / population-aware RL  ---->   lignin-package (one box)
     |                                       |
SMILES CSV                              solvation
```

Generation and RL are based on REINVENT4 (Loeffler et al., *J. Cheminform.* 2024, 16, 20; [doi:10.1186/s13321-024-00812-5](https://doi.org/10.1186/s13321-024-00812-5)). The 3D construction builds on LigninBuilder (Vermaas et al., *ACS Sustainable Chem. Eng.* 2019, 7, 3443–3453; [doi:10.1021/acssuschemeng.8b05665](https://doi.org/10.1021/acssuschemeng.8b05665)).

## Installation

```bash
conda env create -f environment.yml
conda activate ligninpage
```

Building structures also needs [VMD](https://www.ks.uiuc.edu/Research/vmd/)
with the LigninBuilder plugin and [NAMD](https://www.ks.uiuc.edu/Research/namd/):

```bash
export VMD_EXECUTABLE=/path/to/vmd
export NAMD_EXECUTABLE=/path/to/namd3
```

## (a) Generate lignin SMILES

Set the model and data paths in each TOML file, then run:

```bash
lignin-generate -l prior.log configs/train_prior.toml           # train the generative prior from scratch
lignin-generate -l rl.log configs/biomass-toml/RL_poplar.toml   # population-aware RL
lignin-generate -l sampling.log configs/sampling.toml           # sample a population
```

The generative prior is trained from scratch: training starts from an untrained model that holds only the dataset's vocabulary. `train_prior.toml` uses `run_type = "transfer_learning"` because that is the name of REINVENT4's training mode; no pre-trained model is fine-tuned. The trained prior used in the paper is `configs/prior/lignin_generator.model`.

RL configurations for several feedstocks are in [configs/biomass-toml](configs/biomass-toml/); copy the closest one and set the targets for your lignin.

## (b) Build MD-ready systems

```bash
lignin-to-3d --input sampling.csv --output structures   # build and minimize each molecule
lignin-package --input structures                       # pack them into one box
```

The input needs a `SMILES` column (CSV/TSV) or one SMILES per line (`.smi`).
`lignin-to-3d` writes a minimized `lignin_min.psf`/`.pdb` per molecule and a
`conversion_results.csv` listing successes and failures. `lignin-package`
writes `packed_lignin.psf`/`.pdb` to `structures_packed`.

Missing CHARMM parameters are copied from the closest atom type, as in LigninBuilder. Check them before production simulations. The structures are minimized in vacuum, not equilibrated.

## License

Code taken from REINVENT4 keeps its Apache-2.0 license. 