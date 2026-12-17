# Plate viewer

Reads per marker, error rate and haplotype calls for a 96-well amplicon plate.

To view haplotype calls, drag in the `page_data.json` that `error_rate_analysis.py` writes. The file is checked before anything is drawn: missing wells, wrong marker names, read counts that are not numbers and similar problems are listed by well and field.

The file is read in the browser only. Nothing is uploaded, and this repository holds no plate data.

## Optional field

`meta.control_exclude`: a list of `[strain, marker]` pairs to leave out of the "false calls in controls" count, for example `[["NF135", "ama1"]]` for a known dropout.

## Read QC from FASTQ

Drop the run's `fastq_pass` folder (with its `barcode01` ... `barcode96` subfolders) together with the pipeline's `amplicons.tsv`, and optionally a `samples.tsv` (columns `barcode`, `well`, and `label` / `category` if you have them). Nothing about the markers is built into the site: they come from `amplicons.tsv`, so a panel with other markers or other regions works the same way.

Each read is assigned to a marker with the rules of `scripts/03a_trim_primers.py` (last 21 nt of each primer, up to 3 edits, FW and reverse-complemented RV each found once, either strand, insert 0.8-1.2 x reference). On three Testplate 2 barcodes (A1, F4, D8; 455k reads) the counts match the pipeline's `demultiplexMarkerSummary.tsv` to within 3 reads. The site reads about 35 MB of `.fastq.gz` a second, so a 6.5 GB plate takes around 3 minutes.

You can download the counts in the same layout as `demultiplexMarkerSummary.tsv`, plus a per-well QC table.
