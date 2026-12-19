#!/usr/bin/env python3
"""
32_validate_negative_controls.py -- tests the tests.

A validation harness that only ever reports PASS proves nothing. This script
builds a throwaway mirror of the repo in a temp directory, injects one known
defect at a time, re-runs 31_validate_all.py against the mirror, and asserts
that the specific check which should catch that defect actually FAILS.

Nothing here ever writes to the real repo. Every mutation happens inside
tempfile.mkdtemp() and is deleted afterwards.

Usage
  python3 01_scripts/32_validate_negative_controls.py
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NEEDED = [
    ("01_scripts", ["30_firth_power_table.py", "31_validate_all.py"]),
    ("02_intermediate/synplot2_STRICT", None),
    ("02_intermediate/codon_aln_STRICT", None),
    ("05_logs", ["raw_data_sha256.txt"]),
    ("00_raw_data", None),
]

# Each control: (label, mutate(mirror) -> None, test id that must FAIL)
CONTROLS = []


def control(label, test_id):
    def deco(fn):
        CONTROLS.append((label, fn, test_id))
        return fn
    return deco


def build_mirror():
    dst = tempfile.mkdtemp(prefix="sindbis_negctl_")
    for rel, files in NEEDED:
        src = os.path.join(REPO, rel)
        if not os.path.exists(src):
            continue
        tgt = os.path.join(dst, rel)
        os.makedirs(tgt, exist_ok=True)
        if files is None:
            for root, dirs, fs in os.walk(src):
                sub = os.path.relpath(root, src)
                out = os.path.join(tgt, sub) if sub != "." else tgt
                os.makedirs(out, exist_ok=True)
                for f in fs:
                    shutil.copy2(os.path.join(root, f), out)
        else:
            for f in files:
                p = os.path.join(src, f)
                if os.path.isfile(p):
                    shutil.copy2(p, tgt)
    return dst


def run_harness(mirror):
    """Returns {test_id: status}."""
    proc = subprocess.run(
        [sys.executable, os.path.join(mirror, "01_scripts", "31_validate_all.py"),
         "--quick"],
        capture_output=True, text=True, timeout=900)
    out = proc.stdout + proc.stderr
    statuses = {}
    for m in re.finditer(r"^\[(PASS|FAIL|WARN|SKIP)\s*\]\s+(T\d+)", out, re.M):
        statuses[m.group(2)] = m.group(1)
    return statuses, out


# ----------------------------------------------------------------- controls
@control("inject a genuine read of the observed column into the power script", "T10")
def nc_blinding(mirror):
    p = os.path.join(mirror, "01_scripts", "30_firth_power_table.py")
    src = open(p).read()
    src = src.replace(
        "            expected.append(float(parts[2]))",
        "            observed_value = float(parts[1])\n"
        "            expected.append(float(parts[2]))")
    open(p, "w").write(src)


@control("break the reading frame with a 1-nt gap in a codon alignment", "T5")
def nc_frame(mirror):
    d = os.path.join(mirror, "02_intermediate", "codon_aln_STRICT")
    f = next(x for x in sorted(os.listdir(d)) if x.endswith(".codon.aln.fasta"))
    p = os.path.join(d, f)
    lines = open(p).read().split("\n")
    for i, l in enumerate(lines):
        if l and not l.startswith(">") and len(l) > 10:
            # replace a single base with a gap -> one codon has exactly 1 gap
            lines[i] = l[:4] + "-" + l[5:]
            break
    open(p, "w").write("\n".join(lines))


@control("add one extra sequence pair to pairs.txt (README: inflates p-values)", "T7")
def nc_extra_pair(mirror):
    d = os.path.join(mirror, "02_intermediate", "synplot2_STRICT", "nsP123")
    p = os.path.join(d, "pairs.txt")
    rows = [l for l in open(p).read().split("\n") if l.strip()]
    first = rows[0].split()
    rows.append(f"{first[0]} {first[1]}")
    open(p, "w").write("\n".join(rows) + "\n")


@control("truncate synplot_plot.txt so rows no longer match codon count", "T6")
def nc_truncate_plot(mirror):
    p = os.path.join(mirror, "02_intermediate", "synplot2_STRICT",
                     "nsP123", "synplot_plot.txt")
    rows = [l for l in open(p).read().split("\n") if l.strip()]
    open(p, "w").write("\n".join(rows[:-10]) + "\n")


@control("corrupt a raw data file so its checksum no longer matches", "T9")
def nc_checksum(mirror):
    man = os.path.join(mirror, "05_logs", "raw_data_sha256.txt")
    rel = None
    for line in open(man):
        parts = line.split()
        if len(parts) == 2 and os.path.isfile(os.path.join(mirror, parts[1])):
            rel = parts[1]
            break
    if rel is None:
        raise RuntimeError("no raw file available to corrupt")
    p = os.path.join(mirror, rel)
    with open(p, "ab") as fh:
        fh.write(b"\n")


@control("put a negative value in the sd column of the null model", "T8")
def nc_negative_sd(mirror):
    p = os.path.join(mirror, "02_intermediate", "synplot2_STRICT",
                     "nsP123", "synplot_plot.txt")
    rows = [l for l in open(p).read().split("\n") if l.strip()]
    f = rows[5].split()
    f[3] = "-1.0"
    rows[5] = "  ".join(f)
    open(p, "w").write("\n".join(rows) + "\n")


def main():
    print("=" * 78)
    print("NEGATIVE CONTROLS -- each injects one defect and asserts the harness")
    print("catches it. All mutations happen in a temp mirror, never the real repo.")
    print("=" * 78)
    print()

    # Baseline: unmutated mirror must have no FAILs.
    mirror = build_mirror()
    try:
        base, out = run_harness(mirror)
        base_fails = [k for k, v in base.items() if v == "FAIL"]
        if base_fails:
            print(f"[ABORT] baseline mirror already FAILs: {base_fails}")
            print(out[-2000:])
            sys.exit(1)
        print(f"[ OK ] baseline mirror clean ({len(base)} checks, no FAIL)")
    finally:
        shutil.rmtree(mirror, ignore_errors=True)
    print()

    bad = []
    for label, mutate, test_id in CONTROLS:
        mirror = build_mirror()
        try:
            mutate(mirror)
            st, out = run_harness(mirror)
            got = st.get(test_id, "ABSENT")
            if got == "FAIL":
                print(f"[CAUGHT  ] {test_id}  {label}")
            else:
                print(f"[MISSED  ] {test_id}  {label}")
                print(f"            expected {test_id} to FAIL, got {got}")
                bad.append((test_id, label, got))
        except Exception as exc:
            print(f"[ERROR   ] {test_id}  {label}: {exc}")
            bad.append((test_id, label, f"error: {exc}"))
        finally:
            shutil.rmtree(mirror, ignore_errors=True)

    print()
    print("=" * 78)
    if bad:
        print(f"{len(bad)} of {len(CONTROLS)} controls were NOT caught:")
        for t, l, g in bad:
            print(f"  - {t}: {l} (got {g})")
        print("The harness has blind spots. Do not trust a clean run until fixed.")
        print("=" * 78)
        sys.exit(1)
    print(f"All {len(CONTROLS)} negative controls caught. The harness has teeth.")
    print("=" * 78)


if __name__ == "__main__":
    main()
