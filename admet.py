"""
admet.py - developability filters applied to a structure, with the reason a
compound fails and what the rule was built to predict.

A rule set that returns "fails Lipinski" and stops is useless at the bench.
Every result here names the property that broke the rule, by how much, and
what that property predicts about the compound's behaviour, so a medicinal
chemist can decide whether it matters for this series.

Paul Gikonda
"""

from __future__ import annotations

from dataclasses import dataclass, field

import molecule as mol


@dataclass
class RuleResult:
    """One filter applied to one compound."""

    rule: str
    passes: bool
    violations: list[str] = field(default_factory=list)
    detail: dict[str, float] = field(default_factory=dict)
    purpose: str = ""

    def __str__(self) -> str:
        head = f"{self.rule}: {'pass' if self.passes else 'fail'}"
        if self.violations:
            head += "\n  " + "\n  ".join(self.violations)
        return head


def _desc(smiles: str) -> dict[str, float]:
    return mol.descriptors(mol.parse_smiles(smiles))


# ----------------------------------------------------------------------------
# Oral absorption
# ----------------------------------------------------------------------------

def lipinski(smiles: str, allowed_violations: int = 1) -> RuleResult:
    """Lipinski's rule of five.

    Derived from compounds that reached phase II, so it describes where oral
    drugs have historically been found, not where they can exist. Lipinski
    himself allowed one violation. Antibiotics, antifungals, vitamins and
    cardiac glycosides are explicit exceptions, and substrates of active
    transporters break it routinely.
    """
    d = _desc(smiles)
    limits = [("MW", d["MW"], 500.0, "slows passive diffusion across membrane"),
              ("cLogP", d["cLogP"], 5.0, "drives plasma protein binding, "
                                         "CYP metabolism and hERG risk"),
              ("HBD", d["HBD"], 5.0, "costs desolvation energy on entering "
                                     "the bilayer"),
              ("HBA", d["HBA"], 10.0, "costs desolvation energy on entering "
                                      "the bilayer")]
    viol = [f"{n} = {v:.2f}, over {lim:.0f} by {v - lim:.2f} - {why}"
            for n, v, lim, why in limits if v > lim]
    return RuleResult("Lipinski rule of five", len(viol) <= allowed_violations,
                      viol, d,
                      "predicts oral absorption by passive diffusion")


def veber(smiles: str) -> RuleResult:
    """Veber's rules: rotatable bonds <= 10 and TPSA <= 140 A^2.

    From rat oral bioavailability data, and a better predictor of it than
    molecular weight. Rotatable-bond count is a proxy for the entropic cost of
    freezing a flexible molecule into its bound conformation.
    """
    d = _desc(smiles)
    viol = []
    if d["RotB"] > 10:
        viol.append(f"RotB = {d['RotB']:.0f}, over 10 - conformational "
                    "entropy cost on binding")
    if d["TPSA"] > 140:
        viol.append(f"TPSA = {d['TPSA']:.1f}, over 140 - too polar to cross "
                    "the membrane unaided")
    return RuleResult("Veber", not viol, viol, d,
                      "predicts oral bioavailability in rat")


def ghose(smiles: str) -> RuleResult:
    """Ghose filter: a drug-like window rather than an upper bound.

    160 <= MW <= 480, -0.4 <= logP <= 5.6, 20 <= atoms <= 70. The lower bounds
    matter: a fragment that passes Lipinski trivially is not a drug candidate,
    it is a starting point.
    """
    d = _desc(smiles)
    viol = []
    if not 160 <= d["MW"] <= 480:
        viol.append(f"MW = {d['MW']:.1f}, outside 160-480")
    if not -0.4 <= d["cLogP"] <= 5.6:
        viol.append(f"cLogP = {d['cLogP']:.2f}, outside -0.4 to 5.6")
    if not 20 <= d["HeavyAtoms"] <= 70:
        viol.append(f"{d['HeavyAtoms']:.0f} heavy atoms, outside 20-70")
    return RuleResult("Ghose", not viol, viol, d,
                      "defines a drug-like window, with lower bounds")


def egan(smiles: str) -> RuleResult:
    """Egan egg: TPSA <= 131.6 and logP <= 5.88, from absorption data."""
    d = _desc(smiles)
    viol = []
    if d["TPSA"] > 131.6:
        viol.append(f"TPSA = {d['TPSA']:.1f}, over 131.6")
    if d["cLogP"] > 5.88:
        viol.append(f"cLogP = {d['cLogP']:.2f}, over 5.88")
    return RuleResult("Egan", not viol, viol, d, "predicts human absorption")


def muegge(smiles: str) -> RuleResult:
    """Muegge: a pharmacophore-point filter, stricter than Lipinski."""
    d = _desc(smiles)
    viol = []
    if not 200 <= d["MW"] <= 600:
        viol.append(f"MW = {d['MW']:.1f}, outside 200-600")
    if not -2 <= d["cLogP"] <= 5:
        viol.append(f"cLogP = {d['cLogP']:.2f}, outside -2 to 5")
    if d["TPSA"] > 150:
        viol.append(f"TPSA = {d['TPSA']:.1f}, over 150")
    if d["RotB"] > 15:
        viol.append(f"RotB = {d['RotB']:.0f}, over 15")
    if d["HBA"] > 10:
        viol.append(f"HBA = {d['HBA']:.0f}, over 10")
    if d["HBD"] > 5:
        viol.append(f"HBD = {d['HBD']:.0f}, over 5")
    return RuleResult("Muegge", not viol, viol, d, "drug-likeness filter")


# ----------------------------------------------------------------------------
# Fragment and lead space
# ----------------------------------------------------------------------------

def rule_of_three(smiles: str) -> RuleResult:
    """Congreve's rule of three, for fragment screening libraries."""
    d = _desc(smiles)
    viol = []
    if d["MW"] > 300:
        viol.append(f"MW = {d['MW']:.1f}, over 300")
    if d["cLogP"] > 3:
        viol.append(f"cLogP = {d['cLogP']:.2f}, over 3")
    if d["HBD"] > 3:
        viol.append(f"HBD = {d['HBD']:.0f}, over 3")
    if d["HBA"] > 3:
        viol.append(f"HBA = {d['HBA']:.0f}, over 3")
    if d["RotB"] > 3:
        viol.append(f"RotB = {d['RotB']:.0f}, over 3")
    return RuleResult("Rule of three (fragments)", not viol, viol, d,
                      "defines fragment screening space")


def lead_likeness(smiles: str) -> RuleResult:
    """Lead-like space: MW 250-350, logP 1-3, RotB <= 7.

    Optimisation adds weight and lipophilicity, typically 80-100 Da and one
    logP unit between hit and candidate. Starting at the Lipinski boundary
    leaves nowhere to go.
    """
    d = _desc(smiles)
    viol = []
    if not 250 <= d["MW"] <= 350:
        viol.append(f"MW = {d['MW']:.1f}, outside 250-350")
    if not 1 <= d["cLogP"] <= 3:
        viol.append(f"cLogP = {d['cLogP']:.2f}, outside 1-3")
    if d["RotB"] > 7:
        viol.append(f"RotB = {d['RotB']:.0f}, over 7")
    return RuleResult("Lead-likeness", not viol, viol, d,
                      "leaves room for optimisation")


# ----------------------------------------------------------------------------
# Efficiency metrics
# ----------------------------------------------------------------------------

def ligand_efficiency(pic50: float, heavy_atoms: int) -> float:
    """LE = 1.37 * pIC50 / heavy atoms, in kcal/mol per heavy atom.

    The metric that stops a series being optimised by adding mass. A target of
    0.3 or above is the usual ambition for a tractable target.
    """
    return 1.37 * pic50 / heavy_atoms


def lipophilic_efficiency(pic50: float, logp: float) -> float:
    """LipE (LLE) = pIC50 - logP.

    Potency bought with lipophilicity is not progress: logP raises affinity
    for almost any hydrophobic pocket, and raises clearance, protein binding
    and hERG liability with it. 5 or above is a healthy series.
    """
    return pic50 - logp


def ligand_efficiency_lipophilicity(pic50: float, logp: float,
                                    heavy_atoms: int) -> float:
    """LELP = logP / LE. Below 10 is good, above 30 is a warning."""
    le = ligand_efficiency(pic50, heavy_atoms)
    return logp / le if le else float("inf")


# ----------------------------------------------------------------------------
# Liability flags
# ----------------------------------------------------------------------------

def herg_risk(smiles: str) -> RuleResult:
    """Flag the structural combination associated with hERG blockade.

    A basic nitrogen plus high lipophilicity plus an aromatic system is the
    classic hERG pharmacophore. It is a flag to run the assay, not a
    prediction: plenty of compounds with this profile are clean.
    """
    m = mol.parse_smiles(smiles)
    d = mol.descriptors(m)
    basic_n = sum(1 for i, el in enumerate(m.elements)
                  if el == "N" and not m.aromatic[i]
                  and m.bond_order_sum(i) <= 3)
    aromatic = sum(1 for a in m.aromatic if a)
    risk = basic_n >= 1 and d["cLogP"] > 3.0 and aromatic >= 6
    viol = []
    if risk:
        viol.append(f"basic nitrogen present, cLogP = {d['cLogP']:.2f} > 3, "
                    f"{aromatic} aromatic atoms: the classic hERG "
                    "pharmacophore. Run the patch-clamp assay.")
    return RuleResult("hERG structural alert", not risk, viol, d,
                      "flags the basic amine / lipophilic / aromatic "
                      "combination")


def bbb_likely(smiles: str) -> RuleResult:
    """Blood-brain barrier penetration by the usual property window.

    TPSA < 90, MW < 450, HBD <= 3, 1 < logP < 4. Useful in both directions:
    for a CNS target it is a goal, and for a peripheral target it is a
    liability to design out.
    """
    d = _desc(smiles)
    fails = []
    if d["TPSA"] >= 90:
        fails.append(f"TPSA = {d['TPSA']:.1f}, at or over 90")
    if d["MW"] >= 450:
        fails.append(f"MW = {d['MW']:.1f}, at or over 450")
    if d["HBD"] > 3:
        fails.append(f"HBD = {d['HBD']:.0f}, over 3")
    if not 1 < d["cLogP"] < 4:
        fails.append(f"cLogP = {d['cLogP']:.2f}, outside 1-4")
    return RuleResult("CNS penetration likely", not fails, fails, d,
                      "property window for crossing the blood-brain barrier")


# ----------------------------------------------------------------------------
# Profile
# ----------------------------------------------------------------------------

ALL_RULES = {
    "lipinski": lipinski, "veber": veber, "ghose": ghose, "egan": egan,
    "muegge": muegge, "lead_likeness": lead_likeness,
    "rule_of_three": rule_of_three, "herg_risk": herg_risk,
    "bbb_likely": bbb_likely,
}


def profile(smiles: str, rules: list[str] | None = None
            ) -> dict[str, RuleResult]:
    names = rules or ["lipinski", "veber", "egan", "ghose", "muegge",
                      "lead_likeness", "herg_risk", "bbb_likely"]
    return {n: ALL_RULES[n](smiles) for n in names}


def report(smiles: str, name: str = "", rules: list[str] | None = None) -> str:
    d = _desc(smiles)
    lines = [f"{name or smiles}", "=" * max(len(name or smiles), 20)]
    lines.append("  " + "  ".join(f"{k} {v:.2f}" for k, v in d.items()))
    lines.append("")
    for res in profile(smiles, rules).values():
        lines.append("  " + str(res).replace("\n", "\n  "))
    return "\n".join(lines)
