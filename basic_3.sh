#!/bin/bash

# Prompt the user for the input file path
read -p "Enter the path to the input file (e.g., path/to/in1.txt): " INPUT_FILE

# Check if the file exists
if [ ! -f "$INPUT_FILE" ]; then
    echo "Error: File '$INPUT_FILE' not found."
    exit 1
fi

# Run the Python script
py basic_3.py "$INPUT_FILE"
