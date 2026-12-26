"""
Triage a hit series: profile every analogue, then look at the efficiency
metrics, which is where the real decision lives.

    python examples/triage_series.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import admet
import molecule as mol

# A 4-aminoquinoline series with measured pIC50 values.
SERIES = [
    ("MKU-01", "OCCNc1ccnc2cc(Cl)ccc12",                        5.8),
    ("MKU-02", "CN(C)CCCNc1ccnc2cc(Cl)ccc12",                   6.6),
    ("MKU-03", "CCN(CC)CCCNc1ccnc2cc(Cl)ccc12",                 7.1),
    ("MKU-04", "CCN(CC)CCCC(C)Nc1ccnc2cc(Cl)ccc12",             7.4),
    ("MKU-05", "CCCN(CCC)CCCNc1ccnc2cc(Cl)ccc12",               7.6),
    ("MKU-06", "CC(C)N(C(C)C)CCCNc1ccnc2cc(Cl)ccc12",           7.9),
    ("MKU-07", "CCCCN(CCCC)CCCNc1ccnc2cc(Cl)cc(Cl)c12",         8.1),
]


def main() -> None:
    print("SERIES PROFILE\n")
    header = (f"{'id':<8}{'MW':>7}{'cLogP':>7}{'TPSA':>7}{'HA':>5}"
              f"{'pIC50':>7}{'LE':>7}{'LipE':>7}{'LELP':>7}  flags")
    print(header)
    print("-" * len(header))

    rows = []
    for name, smi, pic50 in SERIES:
        d = mol.descriptors(mol.parse_smiles(smi))
        ha = int(d["HeavyAtoms"])
        le = admet.ligand_efficiency(pic50, ha)
        lipe = admet.lipophilic_efficiency(pic50, d["cLogP"])
        lelp = admet.ligand_efficiency_lipophilicity(pic50, d["cLogP"], ha)

        flags = []
        if not admet.lipinski(smi).passes:
            flags.append("Lipinski")
        if not admet.veber(smi).passes:
            flags.append("Veber")
        if not admet.herg_risk(smi).passes:
            flags.append("hERG")
        if not admet.lead_likeness(smi).passes:
            flags.append("lead-like")

        rows.append((name, d, pic50, le, lipe, lelp, flags))
        print(f"{name:<8}{d['MW']:7.1f}{d['cLogP']:7.2f}{d['TPSA']:7.1f}"
              f"{ha:5d}{pic50:7.2f}{le:7.3f}{lipe:7.2f}{lelp:7.1f}  "
              f"{', '.join(flags) if flags else '-'}")

    # ---- The trend that the potency column hides ---------------------------
    print("\nWHAT THE POTENCY COLUMN HIDES\n")
    first, last = rows[0], rows[-1]
    print(f"  pIC50 rose from {first[2]:.1f} to {last[2]:.1f}, "
          f"{last[2] - first[2]:+.1f} log units.")
    print(f"  cLogP rose from {first[1]['cLogP']:.2f} to "
          f"{last[1]['cLogP']:.2f}, {last[1]['cLogP'] - first[1]['cLogP']:+.2f}.")
    print(f"  LipE moved from {first[4]:.2f} to {last[4]:.2f}, "
          f"{last[4] - first[4]:+.2f}.")
    if last[4] <= first[4]:
        print("\n  Every log unit of potency was bought with lipophilicity.")
        print("  LipE has not improved, so nothing has been learned about the")
        print("  binding site: logP raises affinity for almost any hydrophobic")
        print("  pocket, and raises clearance, protein binding and hERG risk")
        print("  with it.")

    best_le = max(rows, key=lambda r: r[3])
    best_lipe = max(rows, key=lambda r: r[4])
    most_potent = max(rows, key=lambda r: r[2])
    print(f"\n  most potent      {most_potent[0]}  pIC50 {most_potent[2]:.1f},"
          f" LipE {most_potent[4]:.2f}")
    print(f"  best LE          {best_le[0]}  LE {best_le[3]:.3f}")
    print(f"  best LipE        {best_lipe[0]}  LipE {best_lipe[4]:.2f}")
    if best_lipe[0] != most_potent[0]:
        print(f"\n  {best_lipe[0]} is the better starting point. It is "
              f"{most_potent[2] - best_lipe[2]:.1f} log units less potent and")
        print(f"  {best_lipe[4] - most_potent[4]:.2f} LipE units better, which "
              "means its potency comes from\n  the fit rather than from grease "
              "— and it leaves room to optimise.")

    print("\n\nFULL PROFILE OF THE RECOMMENDED COMPOUND\n")
    smi = dict((n, s) for n, s, _ in SERIES)[best_lipe[0]]
    print(admet.report(smi, best_lipe[0]))


if __name__ == "__main__":
    main()
