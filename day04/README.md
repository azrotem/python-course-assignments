# Day 04: PTS Construct Concentration Calculator (Web)

## Overview
This project converts the structural biology business logic from Day 3 into an interactive local web application using Flask. It calculates biophysical parameters (average molecular weight and extinction coefficients) and final molar concentrations for PTS protein constructs using the Beer-Lambert law.

## Architecture
* **`app.py`**: The Flask web server that handles file uploads, routing, and HTML rendering.
* **`PTS_constructs_concentration.py`**: The core computational engine. It relies on `pandas` for relational data merging and `Biopython` for molecular weight calculations.
* **`templates/`**: Contains `index.html` (the upload interface) and `results.html` (the dynamically generated data table).

## Requirements
This application requires Python along with the following libraries:
* Flask
* pandas
* biopython

## How to Run the Application
1. Open a terminal in the `day04` directory.
2. Start the local Flask server by running:
   ```bash
   python app.py

## Day 05: Business Logic Unit Testing (Assignment 5)

As part of Assignment 5, this project includes an automated testing suite (`test_PTS_constructs.py`) built with Python's standard `unittest` library. These 4 tests isolate and verify the core biophysical math engine (`calculate_construct`) independently of the Flask web server or CSV file handling. 

The test suite validates:
* **Construct Assembly**: Ensures the `-[PTS]-` placeholder is correctly replaced by the target sequence and returns the proper data structure.
* **Missing Placeholder Handling**: Verifies the code safely traps formatting mistakes by raising a strict `ValueError` if the scaffold string is missing the required placeholder.
* **Empty Sequence Handling**: Verifies the code stops and raises a `ValueError` if an empty PTS string is provided, preventing broken calculations from crashing the server.
* **Numerical Accuracy**: Mathematically proves the calculator's outputs against known ground-truth biophysical values for the PTS1 construct (Extinction Coefficient, Dalton weight, and molar concentrations).