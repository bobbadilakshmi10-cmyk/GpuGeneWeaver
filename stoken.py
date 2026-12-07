# Import URLSafeTimedSerializer from itsdangerous.
# It is used to securely serialize data and generate a signed token.
# It also supports timestamp-based token expiration.
from itsdangerous import URLSafeTimedSerializer

# Define a secret key.
# This key is used to generate and verify the digital signature.
# The same secret key must be used for encoding and decoding.
secret_key = 'codesnm'

# Define a function to encode and sign the given data.
def endata(data):

    # Create a URLSafeTimedSerializer object using the secret key.
    # This object handles data serialization and signature generation.
    serializer = URLSafeTimedSerializer(secret_key)

    # Convert the original data into a signed token.
    # The salt provides an additional purpose-specific signing context.
    # The generated token can safely be included in a URL.
    return serializer.dumps(data, salt='Extrasnm')

# Define a function to decode and verify the signed token.
def dndata(data):

    # Create a serializer object using the same secret key.
    # The same salt must also be used to verify the token.
    serializer = URLSafeTimedSerializer(secret_key)

    # Verify the token's signature.
    # If the signature is valid, return the original data.
    # If the token is modified or invalid, an exception is raised.
    return serializer.loads(data, salt='Extrasnm')