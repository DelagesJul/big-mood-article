#!/bin/bash

# Extract bgen files using plink and perform genetic QC

# inputs: - chromosome number
# output: - bash command

# steps:  - generate plink commands 
#         - convert bgen file to (bim, fam, bed) files
#         - filter on selected subjects
#         - genetic qc

chromosome=$1

filter_cmd=$(python3 -m genetic_extraction.make_extraction_command $chromosome 2>&1)
qc_cmd=$(python3 -m genetic_extraction.make_qc_command $chromosome 2>&1)

$filter_cmd
$qc_cmd
