"""Regression tests for the rule-based ADMET molecular-weight estimate."""
import pytest

from proef.adapters.admet import RuleBasedADMET


@pytest.mark.parametrize(
    ("smiles", "expected_mw"),
    [
        ("c1ccccc1", 78.11),  # benzene, aromatic form
        ("C1=CC=CC=C1", 78.11),  # benzene, Kekule form
        ("CCO", 46.07),  # ethanol
        ("CC(=O)O", 60.05),  # acetic acid
        ("c1ccncc1", 79.10),  # pyridine
        ("c1cc[nH]c1", 67.09),  # pyrrole, explicit [nH]
        ("Clc1ccccc1", 112.56),  # chlorobenzene, two-letter element
        ("CC(=O)Oc1ccccc1C(=O)O", 180.16),  # aspirin
        ("CN1C=NC2=C1C(=O)N(C(=O)N2C)C", 194.19),  # caffeine
        ("[Na+].[Cl-]", 58.44),  # disconnected bracket atoms
    ],
)
def test_rule_based_mw_matches_known_molecules(smiles, expected_mw):
    result = RuleBasedADMET().predict(smiles)
    assert result.mw_da == pytest.approx(expected_mw, rel=0.03)
