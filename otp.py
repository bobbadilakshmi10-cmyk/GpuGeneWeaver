
# Import random module to generate random characters and numbers
import random

# Define a function to generate an OTP
def genotp():

    # Initialize an empty string to store the generated OTP
    otp = ''

    # Generate a list of uppercase alphabets from A to Z
    u_l = [chr(i) for i in range(ord('A'), ord('Z') + 1)]

    # Generate a list of lowercase alphabets from a to z
    s_l = [chr(i) for i in range(ord('a'), ord('z') + 1)]

    # Repeat the loop 2 times to generate 2 sets of OTP characters
    for i in range(2):

        # Select a random uppercase letter
        upper = random.choice(u_l)

        # Generate a random digit between 0 and 9
        digit = random.randint(0, 9)

        # Select a random lowercase letter
        lower = random.choice(s_l)

        # Combine uppercase letter, digit, and lowercase letter
        # and append them to the OTP string
        otp = otp + upper + str(digit) + lower

    # Return the final generated OTP
    return otp

# Call the function and display the generated OTP
print("Generated OTP:", genotp())
