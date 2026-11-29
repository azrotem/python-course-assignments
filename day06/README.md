# Day 06: PTS Construct Concentration Calculator

This folder contains a Flask web app and a calculator for PTS protein
constructs. The calculator validates sequences before calculating average
molecular weight, extinction coefficient, and concentrations. It removes
spaces and newlines, converts residues to uppercase, rejects empty sequences,
and reports characters outside the 20 standard amino acids
(`ACDEFGHIKLMNPQRSTVWY`).

## Features

- Enter one or more constructs in the dynamic input table. Each row accepts an
  optional construct name, a PTS sequence, and an OD280 absorbance value.
- Add and remove rows in the browser; at least one row is always kept. The
  **Load Example** button fills two sample constructs.
- Batch FASTA input is available through the calculator's sequence parser;
  headers beginning with `>` provide construct names, and multi-line sequences
  are combined and validated.
- Upload a CSV with construct and scaffold tables separated by a blank row.
- Review calculated constructs together in a results table and download every
  result as CSV.
- Copy results and use the dilution calculator. Select a construct's stock
  concentration, then enter a target concentration and final volume to get
  required stock and buffer volumes using C1V1 = C2V2. Targets above the stock
  concentration are not achievable by dilution and produce a warning.
- The web pages use a responsive card layout, clear action buttons, and
  prominent validation error banners. Invalid input is reported on the page
  rather than silently ignored.

## Install requirements

Open a terminal in the `day06` folder. Create and activate a virtual
environment, then install the packages listed in `requirements.txt`:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

On macOS or Linux, activate the environment with:

```sh
source .venv/bin/activate
```

## Run the web app

From the `day06` folder, run:

```powershell
python app.py
```

Open the local address printed by Flask. Add constructs to the table and
calculate, or upload a CSV containing the construct and scaffold tables
separated by a blank row.

## Run the tests

From the `day06` folder, run:

```powershell
python -m unittest -v test_PTS_constructs.py
```

The tests cover construct calculations, sequence validation and normalization,
FASTA/plain-sequence parsing, and dilution calculations including invalid
inputs and targets above the stock concentration.
