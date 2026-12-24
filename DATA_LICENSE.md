# Data: source, licence, citation

The code in this repository is under the MIT licence. The following files are made from data of the Vesuvius Challenge and are **not** under the MIT licence:

- everything in `transforms/` (19 maps between public volumes, with the matched points),
- everything in `pictures/` (views of the volumes and of published segments),
- the files with measured values in `evidence/data/`.

They keep the terms of their source: [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/), as stated on the [data page](https://scrollprize.org/data) of the Vesuvius Challenge.
The published segments are not copied here; the program reads them from the open data bucket. The pictures show papyrus fibres and layers. They contain no ink detection and no text.

## Sources

All from the open data bucket `https://vesuvius-challenge-open-data.s3.amazonaws.com/`: the volumes named in each `transform.json` (`<sample>/volumes/`) and the published segments on the older volumes (`<sample>/segments/*/mesh/`).

## Please cite

- Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald,
  David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge - CT Scans of Herculaneum Papyri*. Vesuvius Challenge.
- Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). *EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT*. https://doi.org/10.48550/arXiv.2304.02084
