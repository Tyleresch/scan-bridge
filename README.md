# scan-bridge

**On 23 December 2026, 18 scrolls got new scans in the open data bucket. This carries your work on the older scans over to them.**

![Older scan, new scan with the same numbers, new scan with the carried segment](pictures/before_after.jpg)

*One place per scroll, drawn at random from the published segments. Left half: horizontal cross-section, the segment as dots. Right half: the scan on the segment itself, laid flat.
Blue: right. Orange: the published numbers used in the new scan as they are.*

The new volumes lie 14 to 39 voxels away from the older ones, mostly because their height is scaled by 0.3%. So segments, axis files, fibres and labels made on the older scans
do not fit any more. On 24 December the bucket had no transform for these 18 pairs. Here they are, in the format of the team's own files, with a tool that uses them.

**Tested on all 95 published segments that exist on the older scans, at 2,272 random points: with the old numbers 43% of the points lie on their sheet in the new scan, with the transforms 100%.**

## Use it

```sh
pip install .
# all published segments of a scroll, in the coordinates of its new scan (PHerc0139: 38 segments, under a minute)
python -m scan_bridge segments PHerc0139 --out new
# your own surface, axis file, point collection or fibre
python -m scan_bridge carry my.tifxyz umbilicus.json --transform transforms/PHerc0139/20261223220525-to-20250728140407 --out new
```

The result has the same format and grid as the input: tifxyz folders for VC3D, or the same kind of JSON file. Missing points, turn numbers and names stay.
`--forward` goes the other way, from the new scan to the old one.

The transform files work with the team's programs as they are:

- `vc_render_tifxyz --affine transform.json:inv` renders an old segment on the new scan (from its help text, not tried here).
- `volreg.cli new PAIR --start transform.json` in villa's registration pipeline needs a start transform, and [its design](https://github.com/ScrollPrize/villa/blob/main/foundation/volume-registration/pipeline/DESIGN.md)
  names an automatic one as out of scope for now. All 18 files pass its loader and schema check.

Other pairs of scans: `python -m scan_bridge find PHerc0139 20261223220525 20251107135911`. It streams about 0.2 GB and takes one to two minutes on one processor core.

## Does it matter? The published segments in the new scans

Six of the 18 scrolls have published segments on the older scan. At 2,273 random points on papyrus we took a block of 48³ voxels from the older scan and searched it in the new one.
Where it is found is where the segment should be. None of these places was used to compute the transforms.

| scroll | published segments | places found again | on its sheet, same numbers | on its sheet, carried | distance to its sheet, same numbers | carried | picture alike, same numbers | carried |
|---|---|---|---|---|---|---|---|---|
| PHerc0009B | 18 | 371 of 371 | 68% | **100.0%** | 15 µm | 0.9 µm | 0.23 | 0.91 |
| PHerc0139 | 38 | 415 of 415 | 63% | **100.0%** | 20 µm | 3.7 µm | 0.20 | 0.84 |
| PHerc0211 | 1 | 400 of 400 | 52% | **100.0%** | 26 µm | 1.0 µm | 0.09 | 0.88 |
| PHerc0343 | 1 | 400 of 400 | 18% | **100.0%** | 71 µm | 1.7 µm | 0.02 | 0.92 |
| PHerc0814 | 19 | 418 of 418 | 17% | **100.0%** | 101 µm | 2.2 µm | 0.01 | 0.89 |
| PHerc1447 | 18 | 268 of 269 | 39% | **100.0%** | 44 µm | 1.3 µm | 0.06 | 0.93 |

"On its sheet": at most 3 voxels (26 or 28 µm) away along the normal of the segment. "Distance": median, along the normal.
"Picture alike": correlation of the scan around the segment in both scans, 1 is the same picture, 0 is another place.
All places: [`evidence/data/segments.json`](evidence/data/segments.json).

No segment failed. The segments of PHerc1447 run on beyond the end of the roll: one of the 18 lies almost completely outside, so there was nothing to compare,
and the one place that was not found lies where the new scan is empty.

## The 18 transforms

| scroll | new scan | older scan | apart without transform | error, median | error, 90% |
|---|---|---|---|---|---|
| PHerc0009B | 20261223152530 | 20250521125136 | 15 | 0.45 | 0.88 |
| PHerc0125 | 20261223220532 | 20250821151825 | 25 | 0.46 | 0.85 |
| PHerc0139 | 20261223220525 | 20250728140407 | 28 | 0.71 | 1.44 |
| PHerc0175B | 20261223152650 | 20250521125822 | 28 | 0.57 | 1.11 |
| PHerc0191 | 20261223220531 | 20250821151635 | 28 | 0.56 | 0.84 |
| PHerc0211 | 20261223201402 | 20250821151803 | 31 | 0.58 | 0.89 |
| PHerc0257 | 20261223202814 | 20250821151750 | 22 | 0.37 | 0.56 |
| PHerc0268 | 20261223214137 | 20251110183117 | 21 | 0.77 | 1.28 |
| PHerc0343 | 20261223155043 | 20250521140437 | 28 | 0.64 | 0.85 |
| PHerc0358 | 20261223203033 | 20250821151737 | 19 | 0.60 | 1.24 |
| PHerc0483A | 20261223153213 | 20250521140913 | 25 | 0.62 | 0.99 |
| PHerc0490A | 20261223153121 | 20250521151210 | 16 | 0.58 | 1.09 |
| PHerc0490B | 20261223160523 | 20250521151215 | 14 | 0.44 | 1.01 |
| PHerc0813 | 20261223203449 | 20250821151723 | 19 | 0.21 | 0.47 |
| PHerc0814 | 20261223201937 | 20250804134230 | 27 | 0.34 | 0.71 |
| PHerc1203 | 20261223201356 | 20250820131727 | 23 | 0.62 | 0.74 |
| PHerc1218 | 20261223210333 | 20250521120456 | 39 | 0.69 | 1.19 |
| PHerc1447 | 20261223155235 | 20250521151220 | 35 | 0.64 | 1.26 |

All values in voxels of 8.6 or 9.4 µm.

**How they are made.** 60 random blocks of 56³ voxels from the new volume are searched in the older one by normalised cross-correlation, after a coarse start at an eighth of the resolution.
One affine map is fitted through the matches; matches far off count little.

**How good they are.** The errors in the table are measured on 20 blocks that a second fit did not see. Two more checks against the team's own work:

- For PHerc0125, 20261202110721 to 20250821151825, the team has published a transform. Ours for that pair agrees with it to 0.18 voxels (median) and 0.52 voxels (worst place).
- For PHerc0139 and PHerc0814 the team has published surfaces it carried itself. With the team's transforms, `carry` gives the same points to 0.002 voxels.

## Limits

- One affine map per pair. It cannot follow local bending between two scans. What is left after the map is the error in the tables.
- The matches are automatic. Nobody has judged them by eye block by block, as the team's pipeline does.
- **If the team publishes its own transforms for these pairs, use those.**
- `carry` moves surfaces and points. It does not resample volumes such as ink labels or predictions.

## Check it yourself

```sh
python -m scan_bridge find --pairs pairs.txt --out again                    # all 18 transforms again, about half an hour
python evidence/segments.py measure again.json                              # the table above, about half an hour
python evidence/pictures.py before_after.jpg 2026                           # the picture; another seed draws other places
```

## Licence, citation

The code is under the [MIT licence](LICENSE). Transforms, pictures and measured values are made from data of the Vesuvius Challenge and stay under its terms, see [DATA_LICENSE.md](DATA_LICENSE.md).

I directed this project and used AI (Claude) for the code, the test runs and the writing.
