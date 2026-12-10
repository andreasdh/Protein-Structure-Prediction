#!/usr/bin/env python3
"""Secondary structure of a domain, and whether it changes between two models.

    python3 secondary_structure.py model.cif --domain DUF
    python3 secondary_structure.py intact.cif cleaved.cif --domain DUF

With one structure it prints the strand and helix inventory. With two it
compares them and says whether the fold is the same.

WHY THIS EXISTS. After the kexin cut, the C-terminal part of CCTX2 moves by
about 10 angstrom. Moving is not the same as refolding, and only refolding
would justify searching the structural databases again: the authors already
searched with the cryo-EM fold and found nothing usable, and their stated
reason for hoping is that "the fold observed in the cryo-EM structure might
not be the active form".

So the question is sharp. Does the DUF domain have the same strands and
helices, in the same order along the chain, before and after the cut? If it
does, the domain has moved and a new search returns the same answer. If the
inventory changes, the search is worth repeating.

Compare PREDICTED against PREDICTED (full vs cleaved_AB), not against 9S11.
Comparing a prediction to the experiment mixes the effect of the cut with the
model's own error. 9S11 is the separate check that the intact prediction is
right in the first place.

ASSIGNMENT. Uses pydssp, a pure-Python implementation of the Kabsch and
Sander algorithm, so no binary is needed. The container also carries the
reference binary when the distribution provides it; `cat /opt/versions.txt`
shows it as dssp_binary. To cross-check a single structure by hand:

    apptainer exec $BOLTZ_IMAGE mkdssp model.cif out.dssp

That parser is deliberately not wired in here, because it could not be tested
when this was written, and an untested parser that mis-reads a column is
worse than no parser.

A CAUTION THAT MATTERS. Assignment returns letters whatever you feed it. Run
on deliberately randomised coordinates, pydssp still reports several strand
segments. So read the output next to the per-residue confidence: strands in a
region with low pLDDT are not evidence of anything.
"""

import argparse
import os
import sys

import numpy as np

try:
    import gemmi
except ImportError:
    sys.exit("gemmi not installed. Run 'source env.sh' first.")

try:
    import pydssp
except ImportError:
    sys.exit("pydssp not installed: pip install pydssp")

BACKBONE = ("N", "CA", "C", "O")


def backbone(path, chain=None, lo=None, hi=None):
    """Return (residue numbers, coords of shape (L, 4, 3)).

    Residues missing any backbone atom are skipped, and reported, because a
    gap changes the hydrogen-bonding pattern and so the assignment either
    side of it.
    """
    st = gemmi.read_structure(path)
    # setup_entities() first: without it remove_ligands_and_waters() raises
    # "missing entity_type in chain A" on a plain PDB file, which is what the
    # prediction tools write.
    st.setup_entities()
    st.remove_alternative_conformations()
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    if not len(st):
        sys.exit(f"{path}: no model found")

    nums, xyz, skipped = [], [], 0
    for ch in st[0]:
        if chain and ch.name != chain:
            continue
        for res in ch:
            n = res.label_seq if res.label_seq is not None else res.seqid.num
            if n is None:
                continue
            if lo is not None and not (lo <= n <= hi):
                continue
            atoms = []
            for name in BACKBONE:
                a = res.find_atom(name, "*")
                if a is None:
                    break
                atoms.append([a.pos.x, a.pos.y, a.pos.z])
            if len(atoms) != 4:
                skipped += 1
                continue
            nums.append(int(n))
            xyz.append(atoms)
        if chain:
            break
    if not nums:
        sys.exit(f"{path}: no complete residues in the selected range")
    if skipped:
        print(f"   note  {skipped} residue(s) skipped for missing backbone "
              f"atoms; assignment next to a gap is unreliable")
    return np.array(nums), np.array(xyz, float)


def segments(nums, ss, code):
    """Contiguous runs of one code, as (first, last, length)."""
    out, start = [], None
    for i, c in enumerate(ss):
        broken = i and nums[i] != nums[i - 1] + 1
        if c == code and (start is None or not broken):
            if start is None:
                start = i
        else:
            if start is not None:
                out.append((int(nums[start]), int(nums[i - 1]), i - start))
            start = i if c == code else None
    if start is not None:
        out.append((int(nums[start]), int(nums[-1]), len(ss) - start))
    return out


def assign(path, chain, lo, hi, label):
    nums, xyz = backbone(path, chain, lo, hi)
    ss = "".join(pydssp.assign(xyz, out_type="c3"))
    E = segments(nums, ss, "E")
    H = segments(nums, ss, "H")
    print(f"\n{label}: {os.path.basename(path)}")
    print(f"   {len(nums)} residues, numbered {nums[0]}-{nums[-1]}")
    print(f"   {len(E)} strand(s), {len(H)} helix/helices, "
          f"{ss.count('E')} residues in strands, {ss.count('H')} in helices")
    for i, (a, b, n) in enumerate(E, 1):
        print(f"      E{i:<2d} {a}-{b}  ({n})")
    for i, (a, b, n) in enumerate(H, 1):
        print(f"      H{i:<2d} {a}-{b}  ({n})")
    return nums, ss, E, H


def compare(a, b):
    nums_a, ss_a, E_a, H_a = a
    nums_b, ss_b, E_b, H_b = b

    # Compare residue by residue, on the numbers present in both, so a
    # different number of modelled residues cannot shift the strings.
    pos_b = {int(n): i for i, n in enumerate(nums_b)}
    shared = [(i, pos_b[int(n)]) for i, n in enumerate(nums_a)
              if int(n) in pos_b]
    if not shared:
        print("\n   FAIL  the two structures share no residue numbers. "
              "Check the numbering before reading anything below.")
        return 1
    same = sum(1 for i, j in shared if ss_a[i] == ss_b[j])
    agree = same / len(shared)

    print(f"\ncomparison over {len(shared)} shared residues")
    print(f"   per-residue agreement: {agree:.1%}")
    print(f"   strands: {len(E_a)} vs {len(E_b)}     "
          f"helices: {len(H_a)} vs {len(H_b)}")

    # Pair segments in sequence order and report how far each has shifted.
    shift_max = 0
    for code, sa, sb in (("E", E_a, E_b), ("H", H_a, H_b)):
        if len(sa) != len(sb):
            print(f"   {code}: different counts, so segments are not paired")
            continue
        for i, ((a1, b1, _), (a2, b2, _)) in enumerate(zip(sa, sb), 1):
            d = max(abs(a1 - a2), abs(b1 - b2))
            shift_max = max(shift_max, d)
            flag = "   <-- moved" if d > 4 else ""
            print(f"   {code}{i:<2d} {a1}-{b1}   vs   {a2}-{b2}   "
                  f"shift {d}{flag}")

    print()
    same_counts = len(E_a) == len(E_b) and len(H_a) == len(H_b)
    if same_counts and agree > 0.85 and shift_max <= 4:
        print("   READING: same inventory, same order, segments within a few "
              "residues.\n   The domain has MOVED, not refolded. A structural "
              "search against this\n   conformation will return what a search "
              "against the original returned.")
        return 0
    if not same_counts:
        print("   READING: the strand or helix count differs. That is what a "
              "refold looks\n   like. Check it is not an artefact first: "
              "compare the per-residue\n   confidence in the changed regions, "
              "and repeat with a second engine and\n   more seeds before "
              "treating it as real.")
        return 0
    print("   READING: same counts, but the segments have shifted or the "
          "agreement is\n   low. Look at which ones moved, and check the "
          "confidence there. This is\n   the ambiguous case; more seeds will "
          "say whether it is signal or noise.")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("structures", nargs="+", help="one or two structures")
    ap.add_argument("--config", default="config.yaml")
    ap.add_argument("--domain", default=None,
                    help="restrict to this domain from config.yaml")
    ap.add_argument("--range", default=None, metavar="LO-HI",
                    help="restrict to this residue range instead")
    ap.add_argument("--chain", default=None)
    args = ap.parse_args()

    lo = hi = None
    if args.range:
        lo, hi = (int(x) for x in args.range.split("-"))
    elif args.domain:
        try:
            import yaml
        except ImportError:
            sys.exit("pyyaml not installed; use --range instead")
        with open(args.config) as fh:
            cfg = yaml.safe_load(fh)
        doms = cfg.get("domains") or {}
        if args.domain not in doms:
            sys.exit(f"{args.domain} not in {args.config}. "
                     f"Have: {', '.join(sorted(doms))}")
        lo, hi = (int(x) for x in doms[args.domain])
        print(f"domain {args.domain}: residues {lo}-{hi} (config numbering)")

    if len(args.structures) > 2:
        sys.exit("one or two structures, not more")

    labels = ["A", "B"] if len(args.structures) == 2 else ["structure"]
    results = [assign(p, args.chain, lo, hi, lab)
               for p, lab in zip(args.structures, labels)]

    if len(results) == 2:
        return compare(*results)
    print("\n   Pass a second structure to compare the two.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
