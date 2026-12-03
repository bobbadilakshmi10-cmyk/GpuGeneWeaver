
# ============================================================
# GENEWEAVER - FLASK APPLICATION
# Login, FASTA Processing and DNA Sequence Analysis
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

# Import inspect to check the scoring function location and parameters.
import inspect


# Display scoring module information in the terminal.
print("SCORING FILE:", inspect.getfile(scan_sequences))
print("FUNCTION PARAMETERS:", inspect.signature(scan_sequences))


# ============================================================
# 1. FLASK APPLICATION CONFIGURATION
# ============================================================

# Create the Flask application.
app = Flask(__name__)

# Get the absolute path of the project directory.
BASE_DIR = Path(__file__).resolve().parent

# Define the data folder.
UPLOAD_FOLDER = BASE_DIR / "data"

# Set the maximum upload size to 5 MB.
app.config["MAX_CONTENT_LENGTH"] = 5 * 1024 * 1024

# Secret key for managing Flask sessions.
# Replace this with a strong random secret before deployment.
app.secret_key = "geneweaver_secret_key"


# ============================================================
# 2. LOGIN CONFIGURATION
# ============================================================

# Sample login credentials.
# Replace these with database authentication for real users.
USERNAME = "admin"
PASSWORD = "admin123"


# ============================================================
# 3. LOGIN PAGE ROUTE
# ============================================================

@app.route("/login", methods=["GET", "POST"])
def login():
    """Display login page and validate user credentials."""

    # Check whether the user submitted the login form.
    if request.method == "POST":

        # Get username and password from the form.
        username = request.form.get("username", "").strip()
        password = request.form.get("password", "")

        # Validate login credentials.
        if username == USERNAME and password == PASSWORD:

            # Store login status in the session.
            session["logged_in"] = True

            # Store the username in the session.
            session["username"] = username

            # Redirect to the home page.
            return redirect(url_for("home"))

        # Display an error for invalid credentials.
        return render_template(
            "login.html",
            error="Invalid username or password"
        )

    # Display the login page.
    return render_template("login.html")


# ============================================================
# 4. LOGOUT PAGE ROUTE
# ============================================================

@app.route("/logout")
def logout():
    """Logout the user and clear session information."""

    # Remove all session data.
    session.clear()

    # Redirect to login page.
    return redirect(url_for("login"))


# ============================================================
# 5. HOME PAGE ROUTE
# ============================================================

@app.route("/")
def home():
    """Display the GeneWeaver home page."""

    # Check whether the user is logged in.
    if not session.get("logged_in"):
        return redirect(url_for("login"))

    # Display index.html.
    return render_template("index.html")


# ============================================================
# 6. APPLICATION HEALTH CHECK API
# ============================================================

@app.route("/api/health")
def health():
    """Check whether the Flask application is running."""

    # Return application status in JSON format.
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

    # Protect the DNA analysis API.
    if not session.get("logged_in"):
        return jsonify({
            "error": "Please login to access DNA analysis."
        }), 401

    try:

        # ====================================================
        # 7.1 GET DATA FROM USER REQUEST
        # ====================================================

        # Get the uploaded FASTA file.
        uploaded_file = request.files.get("fasta_file")

        # Get the target DNA sequence.
        target = request.form.get(
            "target", ""
        ).strip().upper()

        # Get maximum allowed mismatches.
        max_mismatches = int(
            request.form.get("max_mismatches", 3)
        )

        # Get scanning step size.
        step = int(request.form.get("step", 1))


        # ====================================================
        # 7.2 VALIDATE UPLOADED FASTA FILE
        # ====================================================

        # Check whether a file was uploaded.
        if uploaded_file is None or not uploaded_file.filename:
            return jsonify({
                "error": "Please upload a FASTA file."
            }), 400

        # Supported FASTA file extensions.
        allowed_extensions = {
            ".fa",
            ".fasta",
            ".fna"
        }

        # Get the uploaded file extension.
        extension = Path(
            uploaded_file.filename
        ).suffix.lower()

        # Validate file extension.
        if extension not in allowed_extensions:
            return jsonify({
                "error": "Upload a .fa, .fasta, or .fna file."
            }), 400


        # ====================================================
        # 7.3 VALIDATE TARGET DNA SEQUENCE
        # ====================================================

        # Check whether target sequence is provided.
        if not target:
            return jsonify({
                "error": "Enter a target DNA sequence."
            }), 400

        # Clean and standardize target DNA.
        target = clean_dna(target)

        # Check for valid DNA bases.
        if not target or set(target) - set("ACGT"):
            return jsonify({
                "error": "The target must contain only A, C, G, and T."
            }), 400


        # ====================================================
        # 7.4 VALIDATE SCANNING SETTINGS
        # ====================================================

        # Mismatch count cannot be negative or greater than target length.
        if max_mismatches < 0 or max_mismatches > len(target):
            return jsonify({
                "error": "Mismatch count must be between 0 and target length."
            }), 400

        # Step size must be at least 1.
        if step < 1:
            return jsonify({
                "error": "Step must be at least 1."
            }), 400


        # ====================================================
        # 7.5 READ UPLOADED FASTA FILE
        # ====================================================

        # Read and decode the uploaded file.
        file_text = uploaded_file.read().decode("utf-8-sig")

        # Create a list to store cleaned FASTA lines.
        cleaned_lines = []

        # Process each line in the uploaded file.
        for line in file_text.splitlines():

            # Remove unnecessary spaces.
            line = line.strip()

            # Ignore empty lines.
            if not line:
                continue

            # Ignore FASTA comment lines.
            if line.startswith(";"):
                continue

            # Store the cleaned line.
            cleaned_lines.append(line)

        # Combine all lines into FASTA text.
        cleaned_text = "\n".join(cleaned_lines)


        # ====================================================
        # 7.6 PARSE FASTA RECORDS
        # ====================================================

        # Parse FASTA records using BioPython.
        records = list(
            SeqIO.parse(
                StringIO(cleaned_text),
                "fasta"
            )
        )

        # Check whether FASTA records exist.
        if not records:
            return jsonify({
                "error": (
                    "No valid FASTA sequences were found. "
                    "Check that the file contains headers beginning with >."
                )
            }), 400


        # ====================================================
        # 7.7 PREPARE DNA SEQUENCES
        # ====================================================

        # Create a list for cleaned DNA sequences.
        sequences = []

        # Process every FASTA record.
        for record in records:

            # Convert sequence into a string and clean it.
            sequence = clean_dna(str(record.seq))

            # Store non-empty sequences.
            if sequence:
                sequences.append({

                    # Store FASTA sequence identifier.
                    "id": record.id,

                    # Store cleaned DNA sequence.
                    "sequence": sequence
                })

        # Check whether usable sequences exist.
        if not sequences:
            return jsonify({
                "error": "The FASTA file contains no usable sequences."
            }), 400


        # ====================================================
        # 7.8 SCAN DNA SEQUENCES
        # ====================================================

        # Search for target DNA matches.
        results = scan_sequences(
            sequences=sequences,
            target=target,
            max_mismatches=max_mismatches,
            step=step
        )


        # ====================================================
        # 7.9 PREPARE RESULTS FOR FRONTEND
        # ====================================================

        # Display a maximum of 5000 results.
        displayed_results = results[:5000]

        # Return results in JSON format.
        return jsonify({

            # API status.
            "status": "success",

            # Number of sequences processed.
            "sequence_count": len(sequences),

            # Total number of matches.
            "results_count": len(results),

            # DNA analysis results.
            "results": displayed_results,

            # Completion message.
            "message": "DNA scan completed."
        })


    # ========================================================
    # 7.10 HANDLE INPUT ERRORS
    # ========================================================

    except (ValueError, UnicodeDecodeError) as error:

        # Return input error message.
        return jsonify({
            "error": str(error)
        }), 400


    # ========================================================
    # 7.11 HANDLE UNEXPECTED ERRORS
    # ========================================================

    except Exception:

        # Display complete error details in terminal.
        app.logger.exception(
            "GeneWeaver analysis failed"
        )

        # Return a safe error message.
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

    # Return file size error.
    return jsonify({
        "error": "File is too large. Maximum size is 5 MB."
    }), 413


# ============================================================
# 9. START FLASK APPLICATION
# ============================================================

if __name__ == "__main__":

    # Start Flask development server.
    app.run(debug=True)
