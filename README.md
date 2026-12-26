# admet-profiler

Developability filters applied to a structure, with the reason a compound fails
and what the rule was built to predict.

A profiler that returns "fails Lipinski" and stops is useless at the bench.
Every result here names the property that broke the rule, by how much, and
what that property predicts — so a medicinal chemist can judge whether it
matters for this series rather than deleting a compound on a lookup.

## Install

```
git clone https://github.com/dr-paulgikonda/admet-profiler
cd admet-profiler
pip install numpy
```

numpy only. The molecular graph is parsed from a restricted SMILES subset.

## Use

```python
import admet

print(admet.report("CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12", "Chloroquine"))

admet.lipinski(smiles).violations
admet.ligand_efficiency(pic50=7.4, heavy_atoms=22)
admet.lipophilic_efficiency(pic50=7.4, logp=4.6)
```

```
python examples/triage_series.py
```

The example profiles a seven-member 4-aminoquinoline series where potency
climbs 2.3 log units — and shows that **LipE fell by 1.52 over the same span**,
so every log unit of potency was bought with lipophilicity. The most potent
compound is not the one to take forward.

## Why a violation message is a paragraph, not a flag

```
Lipinski rule of five: fail
  cLogP = 6.21, over 5 by 1.21 - drives plasma protein binding, CYP
  metabolism and hERG risk
```

The rule is not the point. Lipinski's limits came from compounds that reached
phase II — they describe where oral drugs have historically been found, not
where they can exist. Antibiotics, antifungals, vitamins and cardiac glycosides
are explicit exceptions, and active-transporter substrates break the rules
routinely. Knowing **which** property failed and what it predicts is what lets
you decide whether the exception applies.

Lipinski allowed one violation himself, so `allowed_violations` defaults to 1
and can be set to 0 when you want the strict form.

## Rules included

| Function | Window | Predicts |
|---|---|---|
| `lipinski` | MW ≤ 500, logP ≤ 5, HBD ≤ 5, HBA ≤ 10 | oral absorption by passive diffusion |
| `veber` | RotB ≤ 10, TPSA ≤ 140 | rat oral bioavailability |
| `ghose` | MW 160–480, logP −0.4–5.6, 20–70 atoms | drug-like window, **with lower bounds** |
| `egan` | TPSA ≤ 131.6, logP ≤ 5.88 | human absorption |
| `muegge` | six simultaneous criteria | drug-likeness, stricter |
| `rule_of_three` | MW ≤ 300, logP ≤ 3, HBD/HBA/RotB ≤ 3 | fragment screening space |
| `lead_likeness` | MW 250–350, logP 1–3, RotB ≤ 7 | room left to optimise |
| `herg_risk` | basic N + logP > 3 + aromatic system | flags the hERG pharmacophore |
| `bbb_likely` | TPSA < 90, MW < 450, HBD ≤ 3, logP 1–4 | CNS penetration |

`ghose` is included specifically for its **lower** bounds. A fragment passes
Lipinski trivially — benzene passes — which tells you nothing. Ghose rejects it
for being too small to be a candidate, which is the useful answer.

`lead_likeness` exists because optimisation adds roughly 80–100 Da and a logP
unit between hit and candidate. A hit that already sits at the Lipinski
boundary has nowhere to go.

## Efficiency metrics

```python
admet.ligand_efficiency(pic50, heavy_atoms)              # want >= 0.3
admet.lipophilic_efficiency(pic50, logp)                 # want >= 5
admet.ligand_efficiency_lipophilicity(pic50, logp, ha)   # want < 10
```

These are what the filters above cannot tell you. A series can pass every rule
at every step and still be going backwards: LE falls whenever potency is bought
by adding atoms, and LipE falls whenever it is bought by adding grease. Potency
from lipophilicity is not progress — logP raises affinity for almost any
hydrophobic pocket, and raises clearance, protein binding and hERG liability
with it.

## hERG

The alert fires on the combination of a basic nitrogen, cLogP above 3 and a
substantial aromatic system. **It is a flag to run the patch-clamp assay, not a
prediction.** Plenty of compounds with this profile are clean. Chloroquine
fires it, and chloroquine is a documented hERG blocker — there is a test
asserting both that it fires there and that it stays silent for paracetamol.

## Tests

```
python tests/test_admet.py
```

Thirteen tests. Six marketed oral drugs must pass Lipinski and Veber; the
underlying descriptors are asserted against PubChem, because if the descriptors
are wrong every rule built on them is decorative.

## Limits

cLogP is an additive approximation with a mean absolute error near 0.5 log
units, so compounds within about half a unit of a logP boundary should be
treated as unresolved rather than passed or failed. No metabolic site
prediction, no PAINS substructure filter, and no CYP isoform flags: those need
a substructure matcher and a curated alert set.

## Licence

MIT.
