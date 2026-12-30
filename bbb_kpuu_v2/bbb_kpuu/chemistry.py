"""RDKit standardization, InChIKey connectivity, and exact ECFP4 Tanimoto utilities."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Sequence

from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

_LFC = rdMolStandardize.LargestFragmentChooser()
_MFGEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


@dataclass(frozen=True)
class StandardizedMolecule:
    """Canonicalized molecule with first-block InChIKey connectivity and basic RDKit descriptors."""

    input_smiles: str
    canonical_smiles: str
    ik14: str
    mw: float
    clogp: float
    tpsa: float
    hbd: int
    hba: int
    rotatable_bonds: int
    aromatic_rings: int
    fsp3: float


def parse_and_standardize(smiles: str) -> tuple[Chem.Mol, StandardizedMolecule]:
    """Desalt via LargestFragmentChooser and return (RDKit Mol, StandardizedMolecule)."""
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("SMILES must be a non-empty string.")
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        raise ValueError(f"Invalid SMILES string: {smiles!r}")
    mol = _LFC.choose(mol)
    Chem.SanitizeMol(mol)
    can = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    ik14 = Chem.MolToInchiKey(mol)[:14]
    meta = StandardizedMolecule(
        input_smiles=smiles,
        canonical_smiles=can,
        ik14=ik14,
        mw=float(Descriptors.MolWt(mol)),
        clogp=float(Descriptors.MolLogP(mol)),
        tpsa=float(rdMolDescriptors.CalcTPSA(mol)),
        hbd=int(Lipinski.NumHDonors(mol)),
        hba=int(Lipinski.NumHAcceptors(mol)),
        rotatable_bonds=int(Lipinski.NumRotatableBonds(mol)),
        aromatic_rings=int(rdMolDescriptors.CalcNumAromaticRings(mol)),
        fsp3=float(rdMolDescriptors.CalcFractionCSP3(mol)),
    )
    return mol, meta


def ecfp4_fingerprint(mol_or_smiles: Chem.Mol | str):
    """Compute Morgan radius=2, 2048-bit ECFP4 fingerprint matching the v2/v3 exclusion contract."""
    if isinstance(mol_or_smiles, str):
        mol, _ = parse_and_standardize(mol_or_smiles)
    else:
        mol = mol_or_smiles
    return _MFGEN.GetFingerprint(mol)


def max_tanimoto_to_reference(
    query_smiles: str, reference_smiles: Sequence[str] | Iterable[str]
) -> float:
    """Compute exact maximum ECFP4 Tanimoto similarity between a query and a reference list."""
    qfp = ecfp4_fingerprint(query_smiles)
    ref_fps = [ecfp4_fingerprint(s) for s in reference_smiles]
    if not ref_fps:
        return 0.0
    return float(max(DataStructs.BulkTanimotoSimilarity(qfp, ref_fps)))
