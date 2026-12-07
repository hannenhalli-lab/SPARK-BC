#!/bin/bash

input_file=$1
colname=$2
awk -v col="$colname" -F'[\t]' 'NR==1 {
	OFS="\t";
    for (i=1; i<=NF; i++) { 
        if ($i == col) { h_col = i;} #print "Found column at:", h_col > "/dev/stderr"; }
    }
    if (h_col == "") { print "Error: Column not found!" > "/dev/stderr"; exit 1; }
    print "samples", $0; next
} 
{	
	OFS="\t";
    split($(h_col), a, ".");
    print a[1] "-" a[2] "-" a[3], $0;
}'  $input_file