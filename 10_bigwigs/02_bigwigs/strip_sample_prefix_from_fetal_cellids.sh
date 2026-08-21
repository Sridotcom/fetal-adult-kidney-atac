CELLID_DIR="/wynton/group/loeb/srivishal/fetal_kidney/full_atac_pipeline/10_bigwigs/01_cellids/june_cellids"

for cellfile in "$CELLID_DIR"/*_fetal; do
    cell=$(basename "$cellfile")
    sed 's/^fetal_[^_]*_[^_]*_[^_]*_//' "$cellfile" > "${cellfile}_clean"
    echo "Done: $cell"
done

