#!/bin/bash

# Ensure the script is running from the directory that contains it (src/benchmarks/topology)
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
cd "$SCRIPT_DIR" || exit 1

INPUT_FILE="topology_benchmark_runs.txt"
OUTPUT_FILE="result_pso.txt"

# Use an absolute output-file path so it is not lost when the working directory changes
ABS_OUTPUT_FILE="$SCRIPT_DIR/$OUTPUT_FILE"

# Clear/create the output file
> "$ABS_OUTPUT_FILE"

# Verify that the test file exists in this directory
if [[ ! -f "$INPUT_FILE" ]]; then
    echo "Error: file $INPUT_FILE not found in $SCRIPT_DIR."
    echo "Make sure the text file is in the same directory as this script."
    exit 1
fi

echo "Starting command execution from $INPUT_FILE..."
echo "Results will be saved in $ABS_OUTPUT_FILE"
echo ""

# Because the executables are created with `make` in src/topology/,
# temporarily move to that directory to launch them
cd ../../topology || { echo "Error: src/topology/ directory not found. Make sure the script is in the correct directory (src/benchmarks/topology/)"; exit 1; }

# Read from the original text file
while IFS= read -r line || [[ -n "$line" ]]; do
    # Remove leading and trailing whitespace
    cmd=$(echo "$line" | sed -e 's/^[[:space:]]*//' -e 's/[[:space:]]*$//')
    
    # Check whether the line is a command (starts with ./ or mpirun)
    if [[ "$cmd" == ./* ]] || [[ "$cmd" == mpirun* ]]; then
        
        # Correct typos in the text file
        # Remove any extra "/topology" after ./ so the executables launch correctly
        cmd=$(echo "$cmd" | sed 's|\./topology/|\./|g')
        
        # Print to the terminal
        echo "start executing $cmd"
        
        # Print to the file
        echo "start executing $cmd" >> "$ABS_OUTPUT_FILE"
        
        # Execute the command and save the output
        eval "$cmd" >> "$ABS_OUTPUT_FILE" 2>&1
    fi
done < "$SCRIPT_DIR/$INPUT_FILE"

echo ""
echo "Execution completed! Check the result_pso.txt file in the benchmark directory."
