# SilicaGuard · Calibration v1.0.0

[Результаты и ограничения модели](ANALYSIS.md) · [Исходные 93 случая](original93.csv) · [Расширенная выборка](expanded.csv)

This research snapshot includes the calculator from commit 17bd5ca for reproducibility.
The model uses published silica gel measurements at 23 °C and hypothetical package
resistance factors. These are sensitivity tests. The scenario counts cannot establish
a field failure probability or certify a specific packet.

Run from this directory using Python 3, NumPy and Node.js. The original run used
NumPy 2.3.5 and Node.js 24. Run in a clean copy because the scripts regenerate CSV files.

    python -m pip install numpy==2.3.5
    python simulate.py
    python calibrate.py

The first command after installation regenerates the 4,096 baseline rows.
The second compares the calculator against those rows and runs eight paired
profiles plus 24,576 expanded combinations. Keep results.csv in its original
row order when joining by id. See README.txt for the original screening assumptions.
