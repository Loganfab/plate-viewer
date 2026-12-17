# Plate viewer

Reads per marker, error rate and haplotype calls for a 96-well 3-plex amplicon plate (Pfs230, AMA1, CSP).

Open the site, then drag in the `page_data.json` that `error_rate_analysis.py` writes. The file is checked before anything is drawn: missing wells, wrong marker names, read counts that are not numbers and similar problems are listed by well and field.

The file is read in the browser only. Nothing is uploaded, and this repository holds no plate data.

## Optional field

`meta.control_exclude`: a list of `[strain, marker]` pairs to leave out of the "false calls in controls" count, for example `[["NF135", "ama1"]]` for a known dropout.
