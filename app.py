
# ============================================================
# GENEWEAVER - FLASK APPLICATION
# Login, Logout, FASTA Processing and DNA Sequence Analysis
# ============================================================

# Import Path to work with project folders and file locations.
from pathlib import Path

# Import StringIO to convert text into a file-like object.
from io import StringIO

# Import Flask components.
from flask import (
    Flask,
    jsonify,
    render_template,
    request,
    redirect,
    url_for,
    session
)

# Import BioPython to parse FASTA files.
from Bio import SeqIO

# Import DNA cleaning function.
from fastafiles.fasta_pipline import clean_dna

# Import DNA scanning function.
from analysis.scoring import scan_sequences

# Import inspect to check function location and parameters.
import inspect


# Display scoring module information in terminal.
print("SCORING FILE:", inspect.getfile(scan_sequences))
print("FUNCTION PARAMETERS:", inspect.signature(scan_sequences))


# ============================================================
# 1. FLASK APPLICATION CONFIGURATION
# ============================================================

# Create Flask application.
app = Flask(__name__)

# Get absolute project directory.
BASE_DIR = Path(__file__).resolve().parent

# Define data folder.
UPLOAD_FOLDER = BASE_DIR / "data"

# Create data folder if it does not exist.
UPLOAD_FOLDER.mkdir(exist_ok=True)

# Set maximum upload size to 5 MB.
app.config["MAX_CONTENT_LENGTH"] = 5 * 1024 * 1024

# Secret key for Flask sessions.
app.secret_key = "geneweaver_secret_key"


# ============================================================
# 2. LOGIN CONFIGURATION
# ============================================================

# Sample login credentials.
USERNAME = "admin"
PASSWORD = "admin123"


# ============================================================
# 3. LOGIN PAGE ROUTE
# ============================================================

@app.route("/login", methods=["GET", "POST"])
def login():
    """Display login page and validate credentials."""

    # Check whether the login form was submitted.
    if request.method == "POST":

        # Get username and password from form.
        username = request.form.get("username", "").strip()
        password = request.form.get("password", "")

        # Validate login credentials.
        if username == USERNAME and password == PASSWORD:

            # Clear any previous session data.
            session.clear()

            # Store login status.
            session["logged_in"] = True

            # Store username.
            session["username"] = username

            # Redirect to home page.
            return redirect(url_for("home"))

        # Display error for invalid credentials.
        return render_template(
            "login.html",
            error="Invalid username or password"
        )

    # Display login page.
    return render_template("login.html")


# ============================================================
# 4. LOGOUT PAGE ROUTE
# ============================================================

@app.route("/logout", methods=["GET", "POST"])
def logout():
    """Display logout confirmation and clear session."""

    # Check whether the user clicked Yes, Logout.
    if request.method == "POST":

        # Clear all session information.
        session.clear()

        # Redirect the user to login page.
        return redirect(url_for("login"))

    # Display logout confirmation page.
    return render_template("logout.html")


# ============================================================
# 5. HOME PAGE ROUTE
# ============================================================

@app.route("/")
def home():
    """Display GeneWeaver home page."""

    # Check whether user is logged in.
    if not session.get("logged_in"):

        # Redirect unauthenticated users to login.
        return redirect(url_for("login"))

    # Display index.html.
    return render_template("index.html")


# ============================================================
# 6. APPLICATION HEALTH CHECK API
# ============================================================

@app.route("/api/health")
def health():
    """Check whether Flask application is running."""

    # Return application status.
    return jsonify({
        "status": "success",
        "message": "GeneWeaver is running"
    })


# ============================================================
# 7. DNA ANALYSIS API
# ============================================================

@app.route("/api/analyze", methods=["POST"])
def analyze():
    """Read FASTA file and search for target DNA matches."""

    # Check login status.
    if not session.get("logged_in"):
        return jsonify({
            "error": "Please login to access DNA analysis."
        }), 401

    try:

        # ----------------------------------------------------
        # 7.1 GET DATA FROM USER REQUEST
        # ----------------------------------------------------

        # Get uploaded FASTA file.
        uploaded_file = request.files.get("fasta_file")

        # Get target DNA sequence.
        target = request.form.get(
            "target", ""
        ).strip().upper()

        # Get maximum allowed mismatches.
        max_mismatches = int(
            request.form.get("max_mismatches", 3)
        )

        # Get scanning step size.
        step = int(request.form.get("step", 1))


        # ----------------------------------------------------
        # 7.2 VALIDATE UPLOADED FASTA FILE
        # ----------------------------------------------------

        # Check whether file was uploaded.
        if uploaded_file is None or not uploaded_file.filename:
            return jsonify({
                "error": "Please upload a FASTA file."
            }), 400

        # Supported FASTA extensions.
        allowed_extensions = {
            ".fa",
            ".fasta",
            ".fna"
        }

        # Get file extension.
        extension = Path(
            uploaded_file.filename
        ).suffix.lower()

        # Validate extension.
        if extension not in allowed_extensions:
            return jsonify({
                "error": "Upload a .fa, .fasta, or .fna file."
            }), 400


        # ----------------------------------------------------
        # 7.3 VALIDATE TARGET DNA SEQUENCE
        # ----------------------------------------------------

        # Check target sequence.
        if not target:
            return jsonify({
                "error": "Enter a target DNA sequence."
            }), 400

        # Clean target DNA.
        target = clean_dna(target)

        # Check valid DNA bases.
        if not target or set(target) - set("ACGT"):
            return jsonify({
                "error": "The target must contain only A, C, G, and T."
            }), 400


        # ----------------------------------------------------
        # 7.4 VALIDATE SCANNING SETTINGS
        # ----------------------------------------------------

        # Validate mismatch count.
        if max_mismatches < 0 or max_mismatches > len(target):
            return jsonify({
                "error": "Mismatch count must be between 0 and target length."
            }), 400

        # Validate scanning step.
        if step < 1:
            return jsonify({
                "error": "Step must be at least 1."
            }), 400


        # ----------------------------------------------------
        # 7.5 READ UPLOADED FASTA FILE
        # ----------------------------------------------------

        # Read and decode uploaded file.
        file_text = uploaded_file.read().decode("utf-8-sig")

        # Create list for cleaned FASTA lines.
        cleaned_lines = []

        # Process each line.
        for line in file_text.splitlines():

            # Remove unnecessary spaces.
            line = line.strip()

            # Ignore empty lines.
            if not line:
                continue

            # Ignore FASTA comment lines.
            if line.startswith(";"):
                continue

            # Store cleaned line.
            cleaned_lines.append(line)

        # Combine lines into FASTA text.
        cleaned_text = "\n".join(cleaned_lines)


        # ----------------------------------------------------
        # 7.6 PARSE FASTA RECORDS
        # ----------------------------------------------------

        # Parse FASTA records using BioPython.
        records = list(
            SeqIO.parse(
                StringIO(cleaned_text),
                "fasta"
            )
        )

        # Check whether records exist.
        if not records:
            return jsonify({
                "error": (
                    "No valid FASTA sequences were found. "
                    "Check that the file contains headers beginning with >."
                )
            }), 400


        # ----------------------------------------------------
        # 7.7 PREPARE DNA SEQUENCES
        # ----------------------------------------------------

        # Create list for cleaned DNA sequences.
        sequences = []

        # Process every FASTA record.
        for record in records:

            # Convert sequence into string and clean it.
            sequence = clean_dna(str(record.seq))

            # Store non-empty sequences.
            if sequence:
                sequences.append({
                    "id": record.id,
                    "sequence": sequence
                })

        # Check whether usable sequences exist.
        if not sequences:
            return jsonify({
                "error": "The FASTA file contains no usable sequences."
            }), 400


        # ----------------------------------------------------
        # 7.8 SCAN DNA SEQUENCES
        # ----------------------------------------------------

        # Search for target DNA matches.
        results = scan_sequences(
            sequences=sequences,
            target=target,
            max_mismatches=max_mismatches,
            step=step
        )


        # ----------------------------------------------------
        # 7.9 PREPARE RESULTS FOR FRONTEND
        # ----------------------------------------------------

        # Display maximum 5000 results.
        displayed_results = results[:5000]

        # Return results in JSON format.
        return jsonify({
            "status": "success",
            "sequence_count": len(sequences),
            "results_count": len(results),
            "results": displayed_results,
            "message": "DNA scan completed."
        })


    # --------------------------------------------------------
    # 7.10 HANDLE INPUT ERRORS
    # --------------------------------------------------------

    except (ValueError, UnicodeDecodeError) as error:

        # Return input error.
        return jsonify({
            "error": str(error)
        }), 400


    # --------------------------------------------------------
    # 7.11 HANDLE UNEXPECTED ERRORS
    # --------------------------------------------------------

    except Exception:

        # Display detailed error in terminal.
        app.logger.exception(
            "GeneWeaver analysis failed"
        )

        # Return safe error message.
        return jsonify({
            "error": (
                "Analysis failed. Check the terminal "
                "for the detailed error message."
            )
        }), 500


# ============================================================
# 8. HANDLE LARGE FILE UPLOADS
# ============================================================

@app.errorhandler(413)
def file_too_large(error):
    """Handle files larger than 5 MB."""

    return jsonify({
        "error": "File is too large. Maximum size is 5 MB."
    }), 413


# ============================================================
# 9. START FLASK APPLICATION
# ============================================================

if __name__ == "__main__":

    # Start Flask development server.
    app.run(debug=True)
