
# ============================================================
# FUNCTION: scan_sequences()
# PURPOSE: Scan DNA sequences and identify matching regions
#          based on the allowed number of mismatches.
# ============================================================

# Define a function that accepts DNA sequences, a target sequence,
# the maximum allowed mismatches, and the window movement step.
def scan_sequences(sequences, target, max_mismatches=3, step=1):

    # Initialize an empty list to store all matching DNA regions.
    results = []

    # Iterate through each DNA sequence record in the input.
    for record in sequences:

        # Check whether the current DNA record is a dictionary.
        if isinstance(record, dict):

            # Retrieve the sequence ID from the dictionary.
            # Assign "unknown" if the ID is not available.
            sequence_id = record.get("id", "unknown")

            # Retrieve the DNA sequence from the dictionary.
            # Assign an empty string if the sequence is missing.
            dna_sequence = record.get("sequence", "")

        else:
            # Handle records that are not dictionaries.
            # Convert the record into a string for DNA processing.
            sequence_id = "unknown"
            dna_sequence = str(record)

        # Convert the DNA sequence into uppercase letters
        # to ensure case-insensitive DNA comparison.
        dna_sequence = dna_sequence.upper()

        # Generate sliding-window positions across the DNA sequence.
        # The window size is equal to the target sequence length.
        # The step parameter controls the movement of each window.
        for i in range(0, len(dna_sequence) - len(target) + 1, step):

            # Extract a DNA segment with the same length as the target.
            chunk = dna_sequence[i:i + len(target)]

            # Compare each base in the extracted segment with
            # the corresponding base in the target sequence.
            # Count the total number of mismatched bases.
            mismatches = sum(
                1 for a, b in zip(chunk, target)
                if a != b
            )

            # Check whether the number of mismatches
            # is within the maximum allowed mismatch limit.
            if mismatches <= max_mismatches:

                # Add the matching DNA region and its details
                # to the results list as a dictionary.
                results.append({

                    # Store the original DNA sequence identifier.
                    "id": sequence_id,

                    # Store the starting position of the DNA match.
                    "position": i,

                    # Store the extracted DNA segment.
                    "sequence": chunk,

                    # Store the target DNA sequence used for comparison.
                    "target": target,

                    # Store the total number of mismatched bases.
                    "mismatches": mismatches
                })

    # Return the complete list of DNA regions
    # that satisfy the allowed mismatch condition.
    return results