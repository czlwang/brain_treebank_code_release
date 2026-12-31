# Electrode localization update

[Download localization_v2.zip](localization_v2.zip?raw=true) · [Download just the MNI152 coordinates](elec_coords_full_mni.csv?raw=true)

You can browse the [cortical coordinates](elec_coords_full.csv), [MNI152 coordinates](elec_coords_full_mni.csv) and each participant’s region labels below. These files match the archive byte for byte.

[sub_1](sub_1/depth-wm.csv) · [sub_2](sub_2/depth-wm.csv) · [sub_3](sub_3/depth-wm.csv) · [sub_4](sub_4/depth-wm.csv) · [sub_5](sub_5/depth-wm.csv) · [sub_6](sub_6/depth-wm.csv) · [sub_7](sub_7/depth-wm.csv) · [sub_8](sub_8/depth-wm.csv) · [sub_9](sub_9/depth-wm.csv) · [sub_10](sub_10/depth-wm.csv)

To use the full dataset layout, extract the archive in a **new** dataset directory. It creates the same `localization/` layout as the earlier download. Keep the earlier archive for reproducing published analyses. Record which version you used and regenerate cached features that depend on changed coordinates or regions.

| File in the archive | Rows | Use |
|---|---:|---|
| `elec_coords_full_mni.csv` | 1,696 | Original contact positions in MNI152 space. The columns are `mni152_x`, `mni152_y`, `mni152_z` in mm. |
| `elec_coords_full.csv` | 1,660 | Projections onto inflated fsaverage for surface plots. The three surface components are stored in the original **Z, X, Y** column order. Hemisphere 0 is right and 1 is left. |
| `sub_*/depth-wm.csv` | 1,696 total | Rounded L, I, P voxels after white matter projection, shift distances and three anatomical region labels. |

Join the surface and MNI tables by **ID**. The MNI file includes 36 additional localized contacts. Join MNI to the depth tables by **Subject and Electrode**. Some original surface IDs omit an asterisk present in the depth table, so don't build IDs by concatenating labels. Use the recording's electrode list to determine which channels have signals.

## What changed

![Original Z values, distances to the left and right surfaces, an atlas neighborhood and the difference between cortical and MNI coordinates](corrections.png)

**A. Surface coordinates.** X and Y uniquely identify the original inflated vertex within 0.001 mm for every published contact. In participants 4, 6 and 7, rounding the first component to four decimals and dropping the first character reproduces all 594 original Z values. Eight lost a leading zero. We now write all three components directly from the vertex.

**B. Hemisphere.** Five right-sided shafts had left tags in the source localization files. All 70 contacts were closer to the right pial surface. We use the published hemisphere when choosing the native surface and check it against MNI152 X. We find the closest pial vertex, follow the native spherical registration to fsaverage and read the inflated vertex.

**C. Region lookup.** Reversing a zero-based axis of length 256 gives `255 - P`. Using `256 - P` and then accounting for MATLAB indexing shifted the neighborhood by one voxel. We use the same reversal for the initial lookup, projection to the white surface, final lookup and cortical projection. We preserve the historical neighborhood vote. The surface table's Region field comes from the participant's Destrieux label with the side prefix removed.

**D. MNI152.** We start with the original, unrounded contact and apply the scanner affine from `orig.mgz`, the linear Talairach transform to MNI305 and [FreeSurfer's MNI305 to MNI152 transform](https://surfer.nmr.mgh.harvard.edu/fswiki/CoordinateSystems). The two panels show the same 1,660 contacts. Only the volumetric representation preserves depth along the highlighted shaft.

## Verification

Run the following with Python 3.10+ and a pre-update archive (either the original or the cortical-only correction). This checks file layout, contact identity, region consistency and the expected changes without any scans.

```sh
python localization/check.py /path/to/localization.zip
```

For maintainers with the original reconstructions, [rebuild.py](rebuild.py) regenerates both downloads using NumPy, SciPy and NiBabel. Use the original full-resolution fsaverage, the iELVis lookup table and the ten native FreeSurfer directories in participant order. Each needs its original `elec_recon`, `mri` and `surf` files. The output filenames must be unused.

```sh
python localization/rebuild.py --archive /path/to/localization.zip \
  --subjects "$SUB1" "$SUB2" "$SUB3" "$SUB4" "$SUB5" "$SUB6" "$SUB7" "$SUB8" "$SUB9" "$SUB10" \
  --fsaverage "$SUBJECTS_DIR/fsaverage" --lut /path/to/FreeSurferColorLUTnoFormat.txt \
  --out rebuilt
python localization/check.py /path/to/localization.zip --release rebuilt/localization_v2.zip
```

The checks establish agreement with the reconstruction procedure. They do not independently validate each anatomical assignment.

Data adapted from [Brain Treebank](https://braintreebank.dev/) by Wang et al. ([paper](https://arxiv.org/abs/2411.08343)), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The original hemisphere backgrounds are unchanged.
