# WrappedFlash

**Which Camera Pairs Can We Synchronize from a Single Wrapped Flash?**

[Full paper and experimental appendix (PDF)](WrappedFlash_Full.pdf) · [LaTeX, figures and trial data (ZIP)](WrappedFlash_Replication.zip) · [All 120 results (CSV)](summary.csv)

Given one folded flash row per camera, this code identifies the pairwise delays that agree across every admissible frame boundary. The input model assumes a shared period and an upper bound on the array's temporal span. The image experiments use synthetic data, not camera recordings.

## Reproduce

Clone this repository and run the following in its root using Python 3 with NumPy and Matplotlib. The versions in requirements.txt are those used for the reported results.

```bash
python -m pip install -r requirements.txt
python blocks.py
python experiment.py
python example.py
python appendix.py
```

- **blocks.py** implements the sorted-gap algorithm and checks 16,807 small cases against independent integer shifts.
- **experiment.py** verifies the cut list and regenerates trials.csv, summary.csv, coverage.pdf and strips.pdf using seed 71831.
- **example.py** generates the two-timeline illustration.
- **appendix.py** checks 60,000 trial-method records and generates results.tex.

To build the manuscript, extract the replication ZIP into a separate directory and run `tectonic main.tex` there. The archive includes the precomputed figures, individual trial records, and CVPR style files.

## Reading the results

With eight cameras, a 128-row period and an exact span of 88 rows, consensus accepts 12,817 of 14,000 pairs without a cycle slip. Requiring one globally unique timeline accepts 11,312. These guarantees depend on correct span and localization bounds. At the weakest simulated flash intensity the consensus slip rate reaches 24.87% among accepted pairs. See Appendix D for negative controls.
