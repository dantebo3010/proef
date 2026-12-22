"""ADMET prediction panel — rule-based + extensible.

Two tiers:
  1. Rule-based filters that work without any external dependency
     (Lipinski RO5, Veber, PAINS alert list as SMARTS-free heuristics)
  2. RDKit-computed descriptors when rdkit is installed (optional dep)

The panel returns structured ADMET predictions that feed into the readiness
review and the TPP evaluation. Model-based predictors (QSAR, ML) implement the
same `ADMETPredictor` protocol and are registered alongside.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Protocol


@dataclass
class ADMETResult:
    smiles: str
    mw_da: float | None = None
    logp: float | None = None
    tpsa: float | None = None
    hbd: int | None = None
    hba: int | None = None
    rotatable_bonds: int | None = None
    lipinski_violations: int = 0
    veber_violations: int = 0
    pains_alerts: list[str] = field(default_factory=list)
    flags: list[str] = field(default_factory=list)

    @property
    def passes_lipinski(self) -> bool:
        return self.lipinski_violations <= 1

    @property
    def passes_veber(self) -> bool:
        return (self.rotatable_bonds is not None and self.rotatable_bonds <= 10 and
                self.tpsa is not None and self.tpsa <= 140)

    @property
    def has_pains(self) -> bool:
        return bool(self.pains_alerts)

    def summary(self) -> dict[str, Any]:
        return {"smiles": self.smiles, "mw_da": self.mw_da, "logp": self.logp,
                "tpsa": self.tpsa, "hbd": self.hbd, "hba": self.hba,
                "rotatable_bonds": self.rotatable_bonds,
                "lipinski_violations": self.lipinski_violations,
                "lipinski_pass": self.passes_lipinski,
                "veber_pass": self.passes_veber,
                "pains_alerts": self.pains_alerts, "flags": self.flags}


class ADMETPredictor(Protocol):
    """Protocol for any ADMET prediction backend."""

    def predict(self, smiles: str) -> ADMETResult: ...


# ------------------------------------------------ rule-based (no RDKit)
_PAINS_PATTERNS: list[tuple[str, str]] = [
    ("rhodanine", r"O=C1SCC(=S)S1"),
    ("cyanoacrylate", r"C=C\(C#N\)C(=O)"),
    ("hydroxyphenylhydrazide", r"Nc1ccc(O)cc1C(=O)"),
    ("catechol_methyl_sulfate", r"OS\(=O\)\(=O\)OC"),
]
_ATOMIC_MASSES = {"H": 1.01, "Li": 6.94, "B": 10.81, "C": 12.01, "N": 14.01,
                  "O": 16.00, "F": 19.00, "Na": 22.99, "Mg": 24.31,
                  "Si": 28.09, "P": 30.97, "S": 32.06, "Cl": 35.45,
                  "K": 39.10, "Ca": 40.08, "Fe": 55.85, "Zn": 65.38,
                  "Se": 78.97, "Br": 79.90, "I": 126.90}
_VALENCES = {"B": (3,), "C": (4,), "N": (3, 5), "O": (2,), "Si": (4,),
             "P": (3, 5), "S": (2, 4, 6), "Se": (2, 4, 6), "F": (1,),
             "Cl": (1,), "Br": (1,), "I": (1,), "H": (1,)}
_AROMATIC_VALENCES = {"b": 3, "c": 3, "n": 2, "o": 2, "p": 3, "s": 2, "se": 2}
_BOND_ORDERS = {"-": 1, "=": 2, "#": 3, "$": 4, ":": 1, "~": 1, "/": 1, "\\": 1}


def _estimate_mw(smiles: str) -> float:
    """Estimate MW by parsing SMILES atoms, bonds and implicit hydrogens.

    Handles aromatic/Kekule forms, branches, ring closures (including %nn),
    disconnected components, two-letter elements and bracket atoms with
    explicit H counts such as [nH] or [NH4+]. Aromatic valence is neighbour
    based (benzene c: 3-2=1 H; pyridine n: 2-2=0 H). An approximation for
    common organic molecules, not a full SMILES validator.
    """
    atoms: list[list[Any]] = []
    stack: list[int | None] = []
    rings: dict[str, tuple[int, int | None]] = {}
    previous: int | None = None
    pending: int | None = None
    i = 0
    while i < len(smiles):
        char = smiles[i]
        if char == "(":
            stack.append(previous); i += 1; continue
        if char == ")":
            previous = stack.pop() if stack else None; pending = None; i += 1; continue
        if char == ".":
            previous = None; pending = None; i += 1; continue
        if char in _BOND_ORDERS:
            pending = _BOND_ORDERS[char]; i += 1; continue
        if char.isdigit() or char == "%":
            if char == "%" and i + 2 < len(smiles):
                label, i = smiles[i + 1:i + 3], i + 3
            else:
                label, i = char, i + 1
            if previous is not None:
                if label in rings:
                    other, ring_bond = rings.pop(label)
                    order = pending or ring_bond or 1
                    atoms[previous][3] += order; atoms[other][3] += order
                else:
                    rings[label] = (previous, pending)
            pending = None; continue
        explicit_h: int | None = None
        aromatic = False
        if char == "[":
            end = smiles.find("]", i)
            if end == -1:
                break
            inside = smiles[i + 1:end]
            match = re.match(r"\d*([A-Z][a-z]?|[a-z]{1,2})", inside)
            if not match:
                i = end + 1; continue
            symbol = match.group(1)
            aromatic, element = symbol.islower(), symbol.capitalize()
            h_match = re.search(r"H(\d*)", inside[match.end():])
            explicit_h = int(h_match.group(1) or 1) if h_match else 0
            i = end + 1
        elif smiles.startswith(("Cl", "Br"), i):
            element = smiles[i:i + 2]; i += 2
        elif char in "BCNOPSFI" or char in _AROMATIC_VALENCES:
            aromatic, element = char.islower(), char.upper(); i += 1
        else:
            i += 1; continue
        atoms.append([element, aromatic, explicit_h, 0])
        current = len(atoms) - 1
        if previous is not None:
            order = pending or 1
            atoms[previous][3] += order; atoms[current][3] += order
        previous, pending = current, None
    total = 0.0
    for element, aromatic, explicit_h, bond_order in atoms:
        total += _ATOMIC_MASSES.get(element, 0.0)
        if explicit_h is not None:
            hydrogens = explicit_h
        elif aromatic:
            hydrogens = max(0, _AROMATIC_VALENCES.get(element.lower(), bond_order) - bond_order)
        else:
            valences = _VALENCES.get(element, (bond_order,))
            valence = next((v for v in valences if v >= bond_order), valences[-1])
            hydrogens = max(0, valence - bond_order)
        total += hydrogens * _ATOMIC_MASSES["H"]
    return round(total, 1)


class RuleBasedADMET:
    """Rule-based ADMET estimation without external dependencies.

    Uses SMILES string analysis for approximate molecular weight and
    pattern-matching for PAINS alerts. Accurate descriptor calculation
    (LogP, TPSA, HBD/HBA) requires RDKit via `RDKitADMET`.
    """

    name = "rule-based"

    def predict(self, smiles: str) -> ADMETResult:
        result = ADMETResult(smiles=smiles)
        result.mw_da = _estimate_mw(smiles)
        if (result.mw_da or 0) > 500:
            result.lipinski_violations += 1
            result.flags.append("MW > 500")
        for name, pattern in _PAINS_PATTERNS:
            if re.search(pattern, smiles):
                result.pains_alerts.append(name)
        if result.pains_alerts:
            result.flags.append(f"PAINS: {', '.join(result.pains_alerts)}")
        return result


class RDKitADMET:
    """Full descriptor calculation using RDKit (requires rdkit extra)."""

    name = "rdkit"

    def __init__(self, pains_check: bool = True):
        self.pains_check = pains_check
        from rdkit import Chem
        from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors
        self._Chem = Chem
        self._Descriptors = Descriptors
        self._rdMolDescriptors = rdMolDescriptors
        self._Lipinski = Lipinski

    def predict(self, smiles: str) -> ADMETResult:
        mol = self._Chem.MolFromSmiles(smiles)
        if mol is None:
            result = ADMETResult(smiles=smiles)
            result.flags.append("invalid SMILES")
            return result
        result = ADMETResult(smiles=smiles)
        result.mw_da = round(self._Descriptors.MolWt(mol), 1)
        result.logp = round(self._Descriptors.MolLogP(mol), 2)
        result.tpsa = round(self._rdMolDescriptors.CalcTPSA(mol), 1)
        result.hbd = self._Lipinski.NumHDonors(mol)
        result.hba = self._Lipinski.NumHAcceptors(mol)
        result.rotatable_bonds = self._Lipinski.NumRotatableBonds(mol)
        violations = 0
        if result.mw_da is not None and result.mw_da > 500:
            violations += 1
        if result.logp is not None and result.logp > 5:
            violations += 1
        if result.hbd is not None and result.hbd > 5:
            violations += 1
        if result.hba is not None and result.hba > 10:
            violations += 1
        result.lipinski_violations = violations
        if violations > 1:
            result.flags.append(f"Lipinski violations: {violations}")
        if result.rotatable_bonds is not None and result.rotatable_bonds > 10:
            result.flags.append("rotatable bonds > 10")
        if result.tpsa is not None and result.tpsa > 140:
            result.flags.append("TPSA > 140")
        if self.pains_check:
            pains_smarts = [("rhodanine", "O=C1SCC(=S)S1"),
                            ("cyanoacrylate", "C=C(C#N)C(=O)"),
                            ("hydroxyphenylhydrazide", "Nc1ccc(O)cc1C(=O)"),
                            ("phenolic_sulfate", "OS(=O)(=O)Oc1ccccc1")]
            for name, smarts in pains_smarts:
                patt = self._Chem.MolFromSmarts(smarts)
                if patt and mol.HasSubstructMatch(patt):
                    result.pains_alerts.append(name)
            if result.pains_alerts:
                result.flags.append(f"PAINS: {', '.join(result.pains_alerts)}")
        return result


def get_admet_predictor(prefer_rdkit: bool = True) -> ADMETPredictor:
    """Factory: return the best available ADMET predictor."""
    if prefer_rdkit:
        try:
            return RDKitADMET()
        except ImportError:
            pass
    return RuleBasedADMET()
