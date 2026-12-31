"""Build corrected Brain Treebank localization downloads from the native reconstructions."""

import argparse
import csv
import io
import re
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

import nibabel as nb
import numpy as np
from scipy.spatial import cKDTree

ATLASES = {
    "DesikanKilliany": "aparc+aseg.mgz",
    "DKT": "aparc.DKTatlas+aseg.mgz",
    "Destrieux": "aparc.a2009s+aseg.mgz",
}
# FreeSurfer's linear MNI305 -> MNI152 transform, in millimetres.
TO_152 = np.array(
    [
        [0.9975, -0.0073, 0.0176, -0.0429],
        [0.0146, 1.0009, -0.0024, 1.5496],
        [-0.0130, -0.0093, 0.9971, 1.1840],
        [0, 0, 0, 1],
    ]
)
CORTICAL = "elec_coords_full.csv"
MNI = "elec_coords_full_mni.csv"


def rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def encode(records):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=list(records[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(records)
    return out.getvalue().encode()


def key(label):
    return label.replace("*", "").replace("#", "")


def mesh(root, h, kind):
    return nb.freesurfer.read_geometry(str(root / "surf" / f"{h}h.{kind}"))[0]


def lia(points):
    # Posterior and anterior indices both start at zero. This is its own inverse.
    out = points.copy()
    out[:, 2] = 255 - points[:, 2]
    return out


def region(volume, point, lut, exclude_white):
    x, y, z = point
    cube = volume[x - 1 : x + 2, y - 1 : y + 2, z - 1 : z + 2]
    if cube.shape != (3, 3, 3):
        raise ValueError("Contact outside atlas interior")
    valid = cube[cube != 0]
    if exclude_white:
        valid = valid[(valid != 2) & (valid != 41)]
    # Preserve getRegions.m's vote. If nothing was deleted, MATLAB retains
    # three dimensions and uses the first column of the mode along I.
    if valid.size == 27:
        valid = cube[0, :, 0]
    ids, counts = np.unique(valid, return_counts=True)
    return lut[int(ids[counts.argmax()])] if valid.size else "Unknown"


def assign_depth(root, vox, tkr, overrides, lut):
    volumes = {
        a: np.asarray(nb.load(root / "mri" / name).dataobj)
        for a, name in ATLASES.items()
    }

    def lookup(lip, exclude_white):
        points = lia(np.floor(lip + 0.5).astype(int))
        return [
            {
                a: override if override != "None" else region(v, p, lut, exclude_white)
                for a, v in volumes.items()
            }
            for p, override in zip(points, overrides)
        ]

    raw = lookup(vox, False)
    native = nb.affines.apply_affine(tkr, lia(vox))
    moved = native.copy()
    for h, side in [("l", "Left"), ("r", "Right")]:
        mask = [side + "-Cerebral-White-Matter" in r.values() for r in raw]
        if any(mask):
            white = cKDTree(mesh(root, h, "white"))
            moved[mask] = white.data[white.query(native[mask])[1]]
    lip = lia(nb.affines.apply_affine(np.linalg.inv(tkr), moved))
    depth = np.floor(lip + 0.5).astype(int)
    return depth, np.linalg.norm(moved - native, axis=1), lookup(depth, True)


def mni152(root, image, vox):
    text = (root / "mri/transforms/talairach.xfm").read_text()
    linear = text.split("Linear_Transform =")[1].split(";")[0]
    tal = np.eye(4)
    tal[:3, :] = np.fromstring(linear, sep=" ").reshape(3, 4)
    return nb.affines.apply_affine(TO_152 @ tal @ image.header.get_vox2ras(), lia(vox))


def update_subject(root, sub, depth_rows, cortical, average, lut):
    recon = root / "elec_recon"
    lines = (recon / f"{root.name}PostimpLoc.txt").read_text().splitlines()
    loc = [
        line.split()
        for line in lines
        if line.strip() and not line.startswith(("%", "#"))
    ]
    raw = {key(r[0] + r[1]): r for r in loc}
    annotations = rows((recon / "annotations.csv").read_bytes())
    overrides = {key(r["Electrode"]): r["OverrideRegion"] for r in annotations}
    labels = [key(r["Electrode"]) for r in depth_rows]
    if (
        len(set(labels)) != len(labels)
        or len(raw) != len(loc)
        or set(raw) != set(labels)
    ):
        raise ValueError(f"{sub}: ambiguous or missing contacts")
    image = nb.load(root / "mri/orig.mgz")
    if image.shape[:3] != (256,) * 3 or nb.aff2axcodes(image.affine) != ("L", "I", "A"):
        raise ValueError(f"{sub}: expected a 256 cubed LIA volume")
    tkr = image.header.get_vox2ras_tkr()
    vox = np.array([raw[k][2:5] for k in labels], float)
    mni = mni152(root, image, vox)
    depth, shifts, regions = assign_depth(
        root, vox, tkr, [overrides[k] for k in labels], lut
    )
    mni_rows = []
    for i, (label, row) in enumerate(zip(labels, depth_rows)):
        row.update(dict(zip("LIP", depth[i])))
        row.update(regions[i])
        row["ShiftDist"] = format(shifts[i], ".15g")
        contact = cortical.get(label)
        identifier = contact["ID"] if contact else sub + "-" + row["Electrode"]
        mni_rows.append(
            dict(
                ID=identifier,
                Subject=sub,
                Electrode=row["Electrode"],
                **{f"mni152_{k}": f"{v:.9f}" for k, v in zip("xyz", mni[i])},
            )
        )
        if contact:
            contact["Region"] = re.sub(
                r"^(ctx_[lr]h_|Left-|Right-|ctx-[lr]h-)", "", row["Destrieux"]
            )
            if int(contact["Hemisphere"]) != int(mni[i, 0] < 0):
                raise ValueError(f"{identifier}: check hemisphere")

    # Preserve the published cortical IDs and hemisphere (0 right, 1 left).
    # Do not route contacts by the erroneous side tags in PostimpLoc.
    ras = nb.affines.apply_affine(tkr, lia(depth))
    for side, h in enumerate("rl"):
        indices = [
            i
            for i, k in enumerate(labels)
            if k in cortical and int(cortical[k]["Hemisphere"]) == side
        ]
        if not indices:
            continue
        vertex = cKDTree(mesh(root, h, "pial")).query(ras[indices])[1]
        registered = mesh(root, h, "sphere.reg")[vertex]
        tree, inflated = average[h]
        target = tree.query(registered)[1]
        for i, point in zip(indices, inflated[target]):
            # The original plot uses X and Y for the second and third components.
            cortical[labels[i]].update({k: f"{v:.9f}" for k, v in zip("ZXY", point)})
    if not set(cortical).issubset(raw):
        raise ValueError(f"{sub}: unmatched cortical ID")
    return mni_rows


def build(args):
    lut = {}
    for line in args.lut.read_text().splitlines():
        parts = line.split()
        if parts and parts[0].isdigit():
            lut.setdefault(int(parts[0]), parts[1])
    average = {
        h: (
            cKDTree(mesh(args.fsaverage, h, "sphere.reg")),
            mesh(args.fsaverage, h, "inflated"),
        )
        for h in "rl"
    }
    files = {}
    mni = []
    with ZipFile(args.archive) as source:
        surface = rows(source.read("localization/" + CORTICAL))
        for i, root in enumerate(args.subjects, 1):
            sub = f"sub_{i}"
            path = sub + "/depth-wm.csv"
            depth = rows(source.read("localization/" + path))
            group = [r for r in surface if r["Subject"] == sub]
            contacts = {key(r["Electrode"]): r for r in group}
            if not contacts or len(contacts) != len(group):
                raise ValueError(f"{sub}: bad surface contact set")
            mni.extend(update_subject(root, sub, depth, contacts, average, lut))
            files[path] = encode(depth)
        for h in ("left", "right"):
            name = h + "_hem_clean.png"
            files[name] = source.read("localization/" + name)
    if len(surface) != 1660 or len(mni) != 1696 or len({r["ID"] for r in mni}) != 1696:
        raise ValueError("Unexpected contact inventory")
    files[CORTICAL] = encode(surface)
    files[MNI] = encode(mni)
    args.out.mkdir(parents=True, exist_ok=True)
    with ZipFile(args.out / "localization_v2.zip", "x") as archive:
        for name, data in sorted(files.items()):
            archive.writestr(
                ZipInfo("localization/" + name), data, compress_type=ZIP_DEFLATED
            )
    with (args.out / MNI).open("xb") as f:
        f.write(files[MNI])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--archive", type=Path, required=True, help="Source localization.zip"
    )
    p.add_argument(
        "--subjects",
        type=Path,
        nargs=10,
        required=True,
        metavar="DIR",
        help="Native reconstructions in sub_1 through sub_10 order",
    )
    p.add_argument("--fsaverage", type=Path, required=True)
    p.add_argument(
        "--lut", type=Path, required=True, help="FreeSurferColorLUTnoFormat.txt"
    )
    p.add_argument("--out", type=Path, required=True)
    build(p.parse_args())
