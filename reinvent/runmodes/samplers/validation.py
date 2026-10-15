"""Config Validation"""

from typing import Optional

from reinvent.validation import GlobalConfig, Field


class SectionParameters(GlobalConfig):
    model_file: str
    num_smiles: int
    # Lignin oligomers often require substantially more SMILES tokens than
    # drug-like molecules. This value controls the sampling loop directly.
    max_sequence_length: int = Field(512, ge=64)
    smiles_file: Optional[str] = None
    target_smiles_path: str = ""
    sample_strategy: Optional[str] = "multinomial"  # Mol2Nol
    output_file: str = "samples.csv"
    target_nll_file: str = "target_nll.csv"
    unique_molecules: bool = True
    randomize_smiles: bool = True
    temperature: float = 1.0


class SectionFilter(GlobalConfig):
    smarts: list[str]


class SectionResponder(GlobalConfig):
    endpoint: str
    frequency: Optional[int] = Field(1, ge=1)


class SamplingConfig(GlobalConfig):
    parameters: SectionParameters
    filter: Optional[SectionFilter] = None
    responder: Optional[SectionResponder] = None
