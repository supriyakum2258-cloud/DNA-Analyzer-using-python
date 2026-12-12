
from flask import Flask, render_template, request
from dna import analyze_dna

app = Flask(__name__)


@app.route("/")
def home():
    return render_template("index.html")


@app.route("/analyze", methods=["POST"])
def analyze():

    dna = request.form["dna_sequence"]

    results = analyze_dna(dna)

    if "error" in results:
        return render_template("index.html", error=results["error"])

    return render_template("index.html", results=results)


if __name__ == "__main__":
    app.run(debug=True)




