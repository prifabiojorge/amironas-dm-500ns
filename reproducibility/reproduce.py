"""Single reproduction entry point for the corrected 500 ns package.

Run from this directory:  python -B reproduce.py
Do not run with -O: the checks below rely on assert.

Stages, always executed from the extracted files (nothing is reused
from a previous build; an existing build/ directory is reported and
its figure outputs are overwritten only after the data checks pass):
  1. current/verify_series.py        9 x 5,001 frames; 1,284 means
  2. current/verify_retrospective.py retrospective summaries
  3. current/shared_water/reproduce_hydration.py
                                     208 shared-water events, blocks
                                     [0, 0, 0, 135, 73]
  4. current/shared_water/reproduce_tables.py
                                     Tables S26/S27 rebuilt and checked
  5. Table S28 rebuilt from R54_conditional.csv and checked
  6. baseline/scripts/reproduce.py   15 historical tables, 18 figures
  7. plots.py                        Figures 3, 4, 6 and S2 rebuilt
  8. current/shared_water/render.py  Figure 7 and graphical abstract

Pixel comparison against the accepted figures in ../figures is
reported in build/RESULTS.json. A pixel difference is not silently
accepted: it is quantified (changed pixels, bounding box) and the
font actually resolved is recorded. Data mismatches fail the run.
Use --strict-pixels to also fail on any pixel difference (expected
only in an environment with the same Arial files and Pillow build
used for the accepted artwork).
"""

from pathlib import Path
import csv
import hashlib
import json
import os
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
CURRENT = HERE / "current"
BASELINE = HERE / "baseline"
BUILD = HERE / "build"
STRICT_PIXELS = "--strict-pixels" in sys.argv[1:]


def run(path, *args):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1",
               MPLCONFIGDIR=str(BUILD / "mpl"))
    proc = subprocess.run(
        [sys.executable, "-B", str(path), *args],
        cwd=path.parent, env=env, capture_output=True, text=True)
    print(proc.stdout, end="")
    if proc.returncode != 0:
        print(proc.stderr, file=sys.stderr, end="")
        raise SystemExit(f"FAILED: {path.relative_to(HERE)} "
                         f"exit {proc.returncode}")
    return proc.stdout


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pixel_report(rebuilt, accepted):
    from PIL import Image, ImageChops
    a = Image.open(rebuilt).convert("RGB")
    b = Image.open(accepted).convert("RGB")
    assert a.size == b.size, (rebuilt, a.size, b.size)
    diff = ImageChops.difference(a, b)
    bbox = diff.getbbox()
    changed = 0
    if bbox is not None:
        changed = sum(1 for px in diff.getdata() if px != (0, 0, 0))
    return {
        "size": list(a.size),
        "pixels_identical": bbox is None,
        "changed_pixels": changed,
        "total_pixels": a.size[0] * a.size[1],
        "diff_bbox": list(bbox) if bbox else None,
        "rebuilt_sha256": sha256(rebuilt),
        "accepted_sha256": sha256(accepted),
    }


def main():
    BUILD.mkdir(exist_ok=True)
    results = {"stages": {}}

    out = run(CURRENT / "verify_series.py")
    m = re.search(r"Verified: (\d+) frames; (\d+) window means", out)
    assert m, out
    frames, means = int(m.group(1)), int(m.group(2))
    assert frames == 45009, frames
    assert means == 1284, means
    results["stages"]["series"] = {"frames": frames, "window_means": means}

    run(CURRENT / "verify_retrospective.py")
    results["stages"]["retrospective"] = "verified"

    run(CURRENT / "shared_water" / "reproduce_hydration.py")
    results["stages"]["shared_water_geometry"] = {
        "events": 208, "blocks_B1_B5": [0, 0, 0, 135, 73]}

    run(CURRENT / "shared_water" / "reproduce_tables.py")
    rebuilt = CURRENT / "shared_water" / "rebuilt"
    s26 = rows(rebuilt / "Table_S26.csv")
    s27 = rows(rebuilt / "Table_S27.csv")
    blocks = rows(rebuilt / "blocks.csv")
    coverage = rows(rebuilt / "energy_coverage.csv")
    assert s26 and s27 and blocks and coverage
    cell = [r for r in s26
            if float(r["nm"]) == 0.35 and int(r["deg"]) == 150]
    assert len(cell) == 1 and int(cell[0]["frames"]) == 208, cell
    focal = [r for r in s27 if r["id"] == "3"]
    assert len(focal) == 1, focal
    assert int(focal[0]["n"]) == 5001
    assert int(focal[0]["shared"]) == 208
    assert int(focal[0]["opportunity"]) == 1663, focal
    assert abs(float(focal[0]["conditional_pct"]) - 100 * 208 / 1663) < 1e-9
    assert [int(r["shared"]) for r in blocks] == [0, 0, 0, 135, 73]
    positive_ns = [int(r["ns"]) for r in coverage if int(r["shared"])]
    assert positive_ns == [315, 330, 345, 350, 395, 405, 445], positive_ns
    results["stages"]["tables_S26_S27"] = {
        "S26_rows": len(s26), "S27_rows": len(s27),
        "focal_shared": 208, "focal_opportunity": 1663,
        "conditional_pct": 100 * 208 / 1663,
        "blocks_B1_B5": [0, 0, 0, 135, 73],
        "energy_positive_ns": positive_ns}

    # Table S28 from the retained conditional summaries.
    from decimal import Decimal, ROUND_HALF_UP
    data = rows(CURRENT / "shared_water" / "R54_conditional.csv")
    s28_path = BUILD / "Table_S28.csv"
    groups = {}
    with s28_path.open("w", newline="", encoding="utf8") as f:
        w = csv.writer(f)
        w.writerow(["block", "group", "n", "rotation_q25",
                    "rotation_median", "rotation_q75", "exposure_q25",
                    "exposure_median", "exposure_q75"])
        for block in ("4", "5"):
            for group in ("shared", "different_only", "not_both"):
                a = {x["feature"]: x for x in data
                     if (x["id"], x["block"], x["D_max"], x["group"])
                     == ("3", block, "0.35", group)}
                assert {"rotation", "exposed"} <= set(a), (block, group)
                n = int(a["rotation"]["n"])
                groups[f"B{block}_{group}"] = n
                w.writerow([block, group, n] + [
                    str(Decimal(a[k][z]).quantize(
                        Decimal(unit), rounding=ROUND_HALF_UP))
                    for k, unit in (("rotation", "0.01"),
                                    ("exposed", "0.001"))
                    for z in ("q25", "median", "q75")])
    assert groups == {"B4_shared": 108, "B4_different_only": 10,
                      "B4_not_both": 647, "B5_shared": 61,
                      "B5_different_only": 11, "B5_not_both": 701}, groups
    results["stages"]["table_S28"] = {"group_counts": groups}

    # Historical baseline: always rebuilt, never skipped.
    run(BASELINE / "scripts" / "reproduce.py")
    baseline_report = json.loads(
        (BASELINE / "build" / "REPRODUCTION.json").read_text())
    results["stages"]["baseline"] = baseline_report

    # Figures 3, 4, 6, S2 from the explicit plotting module.
    sys.path.insert(0, str(HERE))
    import plots
    fig_build = BUILD / "figures"
    fig_build.mkdir(parents=True, exist_ok=True)
    data9 = rows(CURRENT / "interface" / "NOVE_SISTEMAS.csv")
    labels = [x["ligand"] for x in data9]
    pairs = rows(CURRENT / "interface" / "CONTRASTES.csv")
    plots.plot_figure_03(data9, labels, fig_build)
    plots.plot_figure_06(data9, labels, fig_build)
    plots.plot_figure_s2(pairs, fig_build)
    plots.plot_figure_04(
        rows(CURRENT / "retrospective" / "markers" / "contrastes.csv"),
        rows(CURRENT / "retrospective" / "markers" / "cruzamento.csv"),
        rows(CURRENT / "retrospective" / "hydration" / "partners.csv"),
        fig_build)
    results["font_resolved"] = plots.FONT_USED
    results["figures"] = {}
    for name in ("Figure_03.png", "Figure_04.png", "Figure_06.png",
                 "Figure_S2.png"):
        results["figures"][name] = pixel_report(
            fig_build / name, ROOT / "figures" / name)

    # Figure 7 and graphical abstract.
    run(CURRENT / "shared_water" / "render.py")
    sw = CURRENT / "shared_water"
    results["figures"]["Figure_07.png"] = pixel_report(
        sw / "Figure_07.png", ROOT / "figures" / "Figure_07.png")
    results["figures"]["Graphical_Abstract.png"] = pixel_report(
        sw / "Graphical_Abstract.png", ROOT / "Graphical_Abstract.png")

    (BUILD / "RESULTS.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf8")
    differing = [n for n, r in results["figures"].items()
                 if not r["pixels_identical"]]
    print(json.dumps(results["stages"], indent=2))
    print("Pixel-identical figures:",
          [n for n in results["figures"] if n not in differing])
    print("Pixel-differing figures:", differing)
    if differing and STRICT_PIXELS:
        raise SystemExit("FAILED: pixel differences under --strict-pixels")
    print("REPRODUCTION COMPLETE (data checks passed)")


if __name__ == "__main__":
    main()
