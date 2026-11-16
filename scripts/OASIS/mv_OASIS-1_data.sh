
#!/bin/bash

SRC="/disk16T1/data/OASIS-1"
DST="$HOME/projects/knockoff_with_side_information/data/original_data/OASIS-1"

mkdir -p "$DST"

cd "$SRC"

# 1. Copy masked MRI
find disc{1..12} -type f \( \
    -path '*/PROCESSED/MPRAGE/T88_111/*_MR1_mpr_n*_anon_111_t88_masked_gfc.hdr' -o \
    -path '*/PROCESSED/MPRAGE/T88_111/*_MR1_mpr_n*_anon_111_t88_masked_gfc.img' \
\) -exec cp --parents {} "$DST" \;

# 2. Copy FSL segmentation
find disc{1..12} -type f \( \
    -path '*/OAS1_*_MR1/FSL_SEG/*_fseg.hdr' -o \
    -path '*/OAS1_*_MR1/FSL_SEG/*_fseg.img' \
\) -exec cp --parents {} "$DST" \;

# 3. Copy TXT files
find disc{1..12} -type f \
    -path '*/OAS1_*_MR1/OAS1_*_MR1.txt' \
    -exec cp --parents {} "$DST" \;

echo "Copy finished!"
