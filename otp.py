# Import random module to generate random characters and numbers
import random

# Define a function to generate OTP
def genotp():

    # Initialize an empty string to store the OTP
    otp = ''

    # Create a list of uppercase letters (A to Z)
    u_l = [chr(i) for i in range(ord('A'), ord('Z') + 1)]

    # Create a list of lowercase letters (a to z)
    s_l = [chr(i) for i in range(ord('a'), ord('z') + 1)]

    # Repeat the loop 2 times to generate 2 sets of characters
    for i in range(2):

        # Select one random uppercase letter
        # Generate one random digit between 0 and 9
        # Select one random lowercase letter
        otp = otp + random.choice(u_l) + str(random.randint(0, 9)) + random.choice(s_l)

    # Return the generated OTP
    return otp