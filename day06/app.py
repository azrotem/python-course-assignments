"""Flask interface for calculating PTS construct concentrations."""

import tempfile
import math
from pathlib import Path

import pandas as pd
from flask import Flask, render_template, request

from PTS_constructs_concentration import (
    calculate_construct,
    calculate_table,
)


app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 10 * 1024 * 1024

SAMPLE_SCAFFOLD = (
    "PKIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIF"
    "WAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKD"
    "LLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLIAADGGYAFKYENGKYDI"
    "KDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNID"
    "TSKVNYGVTVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNK"
    "DKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIPQMSAFWYAVRTAVINAAS"
    "GRQTVDEALKDAQTLEVLFQGPCGG-[PTS]-LPQTGGHHHHHH"
)


@app.get("/")
def homepage():
    return render_template("index.html")


@app.post("/calculate")
def calculate():
    names = request.form.getlist("construct_name")
    sequences = request.form.getlist("pts_sequence")
    absorbance_values = request.form.getlist("absorbance")

    try:
        rows = []
        if not sequences:
            raise ValueError("Add at least one construct.")
        if len(names) != len(sequences) or len(sequences) != len(absorbance_values):
            raise ValueError("Construct rows are incomplete.")

        for row_number, (name, sequence, absorbance_text) in enumerate(
            zip(names, sequences, absorbance_values), start=1
        ):
            try:
                absorbance = float(absorbance_text)
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"Row {row_number}: OD280 must be a number."
                ) from error
            if not math.isfinite(absorbance) or absorbance < 0:
                raise ValueError(
                    f"Row {row_number}: OD280 must be finite and non-negative."
                )

            try:
                result = calculate_construct(
                    SAMPLE_SCAFFOLD,
                    sequence,
                    absorbance,
                )
            except ValueError as error:
                raise ValueError(
                    f"Row {row_number}: {error}"
                ) from error
            construct_name = name.strip()
            rows.append({
                "Protein Name": construct_name or f"Construct {row_number}",
                "PTS Sequence": sequence.strip().upper(),
                "OD280": absorbance,
                **{
                    key: value
                    for key, value in result.items()
                    if key != "Full Sequence"
                },
            })
        result_table = pd.DataFrame(rows)
        table_html = result_table.to_html(
            index=False, classes="results-table", border=0
        )
        csv_data = result_table.to_csv(index=False)
        constructs = [
            {
                "name": row["Protein Name"],
                "stock_concentration": float(row["Concentration (µM)"]),
            }
            for row in rows
        ]
    except (TypeError, ValueError) as error:
        return render_template(
            "index.html",
            error=f"Could not calculate the protein concentration: {error}",
        ), 400

    return render_template(
        "results.html",
        table=table_html,
        csv_data=csv_data,
        constructs=constructs,
    )


@app.post("/upload")
def upload():
    uploaded_file = request.files.get("file")
    if uploaded_file is None or not uploaded_file.filename:
        return render_template(
            "index.html", error="Please choose a CSV file to upload."
        ), 400
    if Path(uploaded_file.filename).suffix.casefold() != ".csv":
        return render_template(
            "index.html", error="The uploaded file must be a CSV."
        ), 400

    try:
        with tempfile.TemporaryDirectory() as temporary_directory:
            temporary_file = Path(temporary_directory) / "upload.csv"
            uploaded_file.save(temporary_file)
            result = calculate_table(temporary_file)
            table_html = result.to_html(index=False, classes="results-table")
            constructs = [
                {
                    "name": str(row["protein name"]),
                    "stock_concentration": float(row["Concentration (µM)"]),
                }
                for _, row in result.iterrows()
            ]
    except ValueError as error:
        return render_template(
            "index.html",
            error=f"Could not validate the uploaded protein data: {error}",
        ), 400
    except (OSError, UnicodeDecodeError, pd.errors.ParserError) as error:
        return render_template("index.html", error=str(error)), 400

    return render_template(
        "results.html",
        table=table_html,
        csv_data=result.to_csv(index=False),
        constructs=constructs,
    )


if __name__ == "__main__":
    app.run(debug=True)
