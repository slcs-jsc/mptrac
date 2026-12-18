#! /bin/bash

# Set up and run the web runner with local test meteorology.

# Install the web runner requirements in a local virtual environment.
python3 -m venv venv
source ./venv/bin/activate
pip install -r requirements.txt

# Start the web runner with the local ERA-Interim test dataset.
python3 app.py --test
