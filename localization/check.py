"""Check the release against a previous Brain Treebank localization.zip (standard library)."""

import argparse
import csv
import io
import math
import re
from pathlib import Path
from zipfile import ZipFile


def read(archive, name):
    data = archive.read("localization/" + name)
    return list(csv.DictReader(io.StringIO(data.decode())))


def check(source, release):
    mni = read(release, "elec_coords_full_mni.csv")
    assert len(mni) == len({r["ID"] for r in mni}) == 1696
    assert all(math.isfinite(float(r["mni152_" + k])) for r in mni for k in "xyz")
    assert (
        release.read("localization/elec_coords_full_mni.csv")
        == (Path(release.filename).parent / "elec_coords_full_mni.csv").read_bytes()
    )
    old, new = [], []
    for i in range(1, 11):
        name = f"sub_{i}/depth-wm.csv"
        for a, b in zip(read(source, name), read(release, name), strict=True):
            assert a.keys() == b.keys()
            assert all(a[k] == b[k] for k in ("Electrode", "ConfType"))
            old.append(a)
            new.append(dict(b, Subject=f"sub_{i}"))
    assert sum(any(a[k] != b[k] for k in "LIP") for a, b in zip(old, new)) == 518
    atlases = ["DesikanKilliany", "DKT", "Destrieux"]
    assert [sum(a[k] != b[k] for a, b in zip(old, new)) for k in atlases] == [
        84,
        80,
        131,
    ]
    assert sum(any(a[k] != b[k] for k in atlases) for a, b in zip(old, new)) == 195
    regions = {}
    for r, d in zip(mni, new, strict=True):
        assert (r["Subject"], r["Electrode"]) == (d["Subject"], d["Electrode"])
        regions[r["ID"]] = re.sub(
            r"^(ctx_[lr]h_|Left-|Right-|ctx-[lr]h-)", "", d["Destrieux"]
        )
    first = read(source, "elec_coords_full.csv")
    second = read(release, "elec_coords_full.csv")
    assert len(second) == len({r["ID"] for r in second}) == 1660
    for a, b in zip(first, second, strict=True):
        assert a.keys() == b.keys()
        assert all(
            a[k] == b[k] for k in ("", "ID", "Subject", "Electrode", "Hemisphere")
        )
        assert all(math.isfinite(float(b[k])) for k in "ZXY")
        assert b["Region"] == regions[b["ID"]]
    for side in ("left", "right"):
        name = f"localization/{side}_hem_clean.png"
        assert source.read(name) == release.read(name)
    print(
        "Verified 1,696 depth and MNI rows, 1,660 cortical rows and 295 atlas changes."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument(
        "--release", type=Path, default=Path(__file__).with_name("localization_v2.zip")
    )
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O to enable checks")
    with ZipFile(args.original) as source, ZipFile(args.release) as release:
        check(source, release)
