"""Rules are checked against drugs whose behaviour is documented."""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import admet
import molecule as mol

ORAL_DRUGS = {
    "chloroquine":  "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",
    "paracetamol":  "CC(=O)Nc1ccc(O)cc1",
    "ibuprofen":    "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
    "aspirin":      "CC(=O)Oc1ccccc1C(=O)O",
    "caffeine":     "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
    "amodiaquine":  "CCN(CC)Cc1cc(Nc2ccnc3cc(Cl)ccc23)ccc1O",
}


def test_every_oral_drug_passes_lipinski():
    for name, smi in ORAL_DRUGS.items():
        assert admet.lipinski(smi).passes, f"{name}: {admet.lipinski(smi)}"


def test_oral_drugs_pass_veber():
    for name, smi in ORAL_DRUGS.items():
        assert admet.veber(smi).passes, name


def test_a_grossly_oversized_molecule_fails():
    big = "C" * 60
    res = admet.lipinski(big)
    assert not res.passes
    assert any("MW" in v for v in res.violations)


def test_chloroquine_raises_the_herg_alert():
    # Chloroquine is a documented hERG blocker and QT-prolonging agent.
    res = admet.herg_risk(ORAL_DRUGS["chloroquine"])
    assert not res.passes
    assert "hERG" in res.violations[0]


def test_paracetamol_does_not_raise_the_herg_alert():
    # Small, not lipophilic, no basic nitrogen.
    assert admet.herg_risk(ORAL_DRUGS["paracetamol"]).passes


def test_one_violation_is_tolerated_and_zero_tolerance_is_available():
    # A C26 alkane breaks only the logP limit, so Lipinski's own
    # one-violation allowance lets it through.
    greasy = "CCCCCCCCCCCCCCCCCCCCCCCCCC"
    assert admet.lipinski(greasy).passes
    assert not admet.lipinski(greasy, allowed_violations=0).passes


def test_violations_say_what_broke_and_by_how_much():
    res = admet.lipinski("CCCCCCCCCCCCCCCCCCCCCCCCCC",
                         allowed_violations=0)
    assert not res.passes
    text = " ".join(res.violations)
    assert "over" in text and "cLogP" in text


def test_fragment_rule_is_stricter_than_lipinski():
    # Chloroquine is a drug, not a fragment.
    smi = ORAL_DRUGS["chloroquine"]
    assert admet.lipinski(smi).passes
    assert not admet.rule_of_three(smi).passes


def test_ghose_rejects_a_fragment_on_its_lower_bound():
    benzene = "c1ccccc1"
    assert admet.lipinski(benzene).passes       # trivially
    res = admet.ghose(benzene)
    assert not res.passes                       # too small to be a candidate
    assert any("160-480" in v or "20-70" in v for v in res.violations)


def test_ligand_efficiency_falls_when_potency_is_bought_with_atoms():
    # +1 log unit of potency for 10 extra heavy atoms is a bad trade.
    before = admet.ligand_efficiency(7.0, 22)
    after = admet.ligand_efficiency(8.0, 32)
    assert after < before


def test_lipophilic_efficiency_punishes_greasy_potency():
    assert admet.lipophilic_efficiency(8.0, 2.0) == 6.0
    assert admet.lipophilic_efficiency(8.0, 6.0) == 2.0


def test_lelp_warns_on_a_lipophilic_series():
    good = admet.ligand_efficiency_lipophilicity(8.0, 2.0, 25)
    bad = admet.ligand_efficiency_lipophilicity(8.0, 6.0, 40)
    assert good < 10 < bad


def test_profile_returns_every_requested_rule():
    out = admet.profile(ORAL_DRUGS["aspirin"])
    assert len(out) == 8
    assert all(isinstance(v, admet.RuleResult) for v in out.values())


def test_descriptors_underlying_the_rules_are_correct():
    # If the descriptors are wrong, every rule above is decorative.
    assert abs(mol.molecular_weight(mol.parse_smiles(
        ORAL_DRUGS["chloroquine"])) - 319.87) < 0.05
    assert abs(mol.tpsa(mol.parse_smiles(
        ORAL_DRUGS["aspirin"])) - 63.6) < 3.0


if __name__ == "__main__":
    for fn in list(globals().values()):
        if callable(fn) and getattr(fn, "__name__", "").startswith("test_"):
            fn()
            print("pass:", fn.__name__)
