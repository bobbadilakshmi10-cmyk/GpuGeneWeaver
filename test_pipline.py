
# ============================================================
# GENEWEAVER - DNA PIPELINE TESTING
# Unit Testing Using Pytest
# ============================================================


# Import Path to handle file and folder paths
from pathlib import Path

# Import pytest to create, manage, and execute test cases
import pytest

# Import DNA processing functions from the Member 1 FASTA pipeline
from fastafiles.fasta_pipeline import (
    clean_dna,       # Converts DNA sequences into uppercase and validates bases
    encode_dna,      # Converts DNA bases into numerical values
    prepare_data,    # Reads FASTA files and generates overlapping DNA chunks
)


# Store the path of the sample FASTA file used for testing
DATA_FILE = Path("data/sample.fasta")


# ============================================================
# TEST CASE 1: LOWERCASE DNA CONVERSION
# ============================================================

def test_lowercase_conversion():
    """Verify that lowercase DNA bases are converted into uppercase."""

    # Pass a lowercase DNA sequence to the clean_dna() function
    # The function should convert all lowercase bases into uppercase
    # Expected output: ATGC

    assert clean_dna("atgc") == "ATGC"


# ============================================================
# TEST CASE 2: INVALID DNA BASE VALIDATION
# ============================================================

def test_invalid_base():
    """Verify that invalid DNA characters raise a ValueError."""

    # Define a DNA sequence containing an invalid character X
    # Valid DNA bases are A, C, G, T, and optionally N
    # The function should reject the invalid character
    # pytest.raises() checks whether the expected exception occurs

    with pytest.raises(ValueError):
        clean_dna("ATGX")


# ============================================================
# TEST CASE 3: DNA NUMERICAL ENCODING
# ============================================================

def test_dna_encoding():
    """Verify that DNA bases are converted into correct numerical codes."""

    # DNA encoding reference:
    # A = 0
    # C = 1
    # G = 2
    # T = 3
    # N = -1

    # Pass the DNA sequence AC GTN to the encoding function
    # encode_dna() returns a NumPy array
    # tolist() converts the NumPy array into a normal Python list
    # Compare the actual output with the expected numerical values

    assert encode_dna("ACGTN").tolist() == [
        0, 1, 2, 3, -1
    ]


# ============================================================
# TEST CASE 4: OVERLAPPING DNA CHUNK GENERATION
# ============================================================

def test_overlapping_chunks():
    """Verify that DNA sequences are divided into overlapping chunks."""

    # Read the sample FASTA file and generate DNA chunks
    # chunk_size=5 means each chunk contains 5 DNA bases
    # step=1 means each new chunk starts one base after the previous chunk

    records = prepare_data(
        DATA_FILE,
        chunk_size=5,
        step=1,
    )

    # Verify that at least one DNA chunk is generated
    assert len(records) > 0

    # Verify that the first DNA chunk contains the expected sequence
    # Expected first chunk: ATGCG
    assert records[0]["sequence"] == "ATGCG"

    # Verify that the second DNA chunk starts one position later
    # Expected second chunk: TGCGT
    assert records[1]["sequence"] == "TGCGT"

    # Verify that consecutive chunks overlap correctly
    # The last four bases of the first chunk must match
    # the first four bases of the second chunk

    assert (
        records[0]["sequence"][1:]
        == records[1]["sequence"][:-1]
    )


# ============================================================
# TEST CASE 5: DNA CHUNK POSITION VALIDATION
# ============================================================

def test_chunk_positions():
    """Verify that generated DNA chunks have correct starting positions."""

    # Read the sample FASTA file and generate overlapping DNA chunks
    # Each chunk contains 5 bases
    # step=1 moves the starting position forward by one base

    records = prepare_data(
        DATA_FILE,
        chunk_size=5,
        step=1,
    )

    # Verify that the first DNA chunk starts at position 1
    assert records[0]["position"] == 1

    # Verify that the second DNA chunk starts at position 2
    assert records[1]["position"] == 2


# ============================================================
# TEST CASE 6: INVALID CHUNK SIZE VALIDATION
# ============================================================

def test_invalid_chunk_size():
    """Verify that zero or negative chunk sizes raise a ValueError."""

    # A valid chunk size must be a positive integer
    # Passing chunk_size=0 is invalid
    # The prepare_data() function should raise ValueError

    with pytest.raises(ValueError):
        prepare_data(DATA_FILE, chunk_size=0)


# ============================================================
# TEST CASE 7: MISSING FASTA FILE VALIDATION
# ============================================================

def test_missing_file():
    """Verify that missing FASTA files raise FileNotFoundError."""

    # Specify the path of a FASTA file that does not exist
    # The prepare_data() function should check whether the file exists
    # If the file is missing, it should raise FileNotFoundError

    with pytest.raises(FileNotFoundError):
        prepare_data("data/missing.fasta")


# ============================================================
# MAIN ENTRY POINT
# ============================================================

if __name__ == "__main__":

    # Execute all test functions in the current Python file
    # __file__ represents the name of the current Python file
    # -v enables verbose mode to display individual test results
    # pytest.main() starts the Pytest testing process

    pytest.main([__file__, "-v"])
