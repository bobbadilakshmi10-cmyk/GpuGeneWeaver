# Import URLSafeTimedSerializer to securely serialize and deserialize data
from itsdangerous import URLSafeTimedSerializer

# Define a secret key used to sign the data
secret_key = 'codesnm'

# Define a function to encrypt/sign the given data
def endata(data):

    # Create a serializer object using the secret key
    serializer = URLSafeTimedSerializer(secret_key)

    # Convert the data into a signed string using the specified salt
    return serializer.dumps(data, salt='Extrasnm')


# Define a function to decrypt/verify the given data
def dndata(data):

    # Create a serializer object using the same secret key
    serializer = URLSafeTimedSerializer(secret_key)

    # Verify the signature and retrieve the original data
    return serializer.loads(data, salt='Extrasnm')