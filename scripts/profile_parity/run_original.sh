#!/bin/sh
# Runs inside the container, from the staged copy of the original repository.
set -eu
cd /work

run() {
    name=$1
    shift
    echo "== $name"
    python3 Scripts/Simulations/MaBoSS_specific.py Fumia2013 "$name.txt" -s "$name" -p 8 "$@" >"logs/$name.log" 2>&1
}

mut=Results/Profiles/subset_mutCNA.csv
rna=Results/Profiles/subset_RNA_norm.csv
mkdir -p logs

# One run per case, with the script's default outputs (from the .reggraph).
run wt
run mutants -m "$mut"
run init_cond -c "$rna"
run rates_basic -rb "$rna" -rf 100
run rates_advanced -ra "$rna" -rf 100
run mutants_rates_basic -m "$mut" -rb "$rna" -rf 100
run all_methods -m "$mut" -c "$rna" -rb "$rna" -ra "$rna" -rf 100

# The same patients with the outputs of two published runs (example2_Linux.sh),
# to check that this setup reproduces the published numbers.
run published_list2 -o ERK1_2,CyclinE,CyclinD,Apoptosis,ATM_ATR,PHDs,mTOR,FADD,MYC,Slug -m "$mut" -rb "$rna" -rf 100
run published_list5 -o RAGS,Rheb,eEF2,Proliferation,RTK,PKC,NF1,TCF,Miz_1,ROS -m "$mut" -rb "$rna" -rf 100
