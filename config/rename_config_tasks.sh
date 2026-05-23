#!/bin/bash

##############################################################################################
#                                                                                            #
# Replace an old_string in a file by a new_string, useful when changing the name of a config #
# Usage : ./replace_string.sh file_name old_string new_string                                #
#                                                                                            #
##############################################################################################

# Check if the number of arguments is correct
if [ "$#" -ne 3 ]; then
    echo "Usage: $0 file_name old_string new_string"
    exit 1
fi

# Assign command-line arguments to variables
file_name="$1"
old_string="$2"
new_string="$3"

# Check if the file exists
if [ ! -f "$file_name" ]; then
    echo "Error: File '$file_name' not found."
    exit 1
fi

# Replace the old string with the new string in the file
sed -i "s/$old_string/$new_string/g" "$file_name"

echo "Replacement complete."
