#!/bin/bash
# Run from inside your git repo clone on Wynton, after git pull.
#
# Fixes the confirmed fetal/adult swap in 05_gene_activity:
#   - the script that reads the ADULT object was sitting in
#     fetal_samples/, and vice versa
#   - the misplaced-adult script also has an undefined
#     `dataset_name` variable bug, fixed here
#   - the superseded incomplete draft (never saves output, no .sh)
#     is deleted
#   - the fetal add_gene_annotations.R is renamed since it doesn't
#     actually add annotations -- it's a UMAP/marker-plot script

set -e
cd "$(git rev-parse --show-toplevel)"

echo "=== Moving the mislabeled-adult (actually fetal) script out of adult_samples/ ==="
git mv 05_gene_activity/adult_samples/gene_activity_final_code.R \
       05_gene_activity/fetal_samples/updated_gene_activity_code/gene_activity_final_code_epithelial_markers.R
git mv 05_gene_activity/adult_samples/gene_activity_final_code.sh \
       05_gene_activity/fetal_samples/updated_gene_activity_code/gene_activity_final_code_epithelial_markers.sh
sed -i 's/Rscript gene_activity_final_code\.R/Rscript gene_activity_final_code_epithelial_markers.R/' \
  05_gene_activity/fetal_samples/updated_gene_activity_code/gene_activity_final_code_epithelial_markers.sh

echo "=== Moving the correct adult script into adult_samples/ ==="
git mv 05_gene_activity/fetal_samples/updated_gene_activity_code/gene_activity_final_code.R \
       05_gene_activity/adult_samples/gene_activity_final_code.R
git mv 05_gene_activity/fetal_samples/updated_gene_activity_code/gene_activity_final_code.sh \
       05_gene_activity/adult_samples/gene_activity_final_code.sh

echo "=== Fixing the undefined dataset_name bug in the now-relocated adult script ==="
sed -i '/^outdir <- /a dataset_name <- "Adult_Final"' 05_gene_activity/adult_samples/gene_activity_final_code.R

echo "=== Deleting the superseded incomplete draft (never saves output, no .sh) ==="
git rm 05_gene_activity/adult_samples/gene_activity_final_code_adult.R

echo "=== Renaming the fetal add_gene_annotations.R -- it doesn't add annotations, it's a plotting script ==="
git mv 05_gene_activity/fetal_samples/updated_gene_activity_code/add_gene_annotations.R \
       05_gene_activity/fetal_samples/updated_gene_activity_code/fetal_final_umap_and_marker_plots.R
git mv 05_gene_activity/fetal_samples/updated_gene_activity_code/add_gene_annotations.sh \
       05_gene_activity/fetal_samples/updated_gene_activity_code/fetal_final_umap_and_marker_plots.sh
sed -i 's/Rscript add_gene_annotations\.R/Rscript fetal_final_umap_and_marker_plots.R/' \
  05_gene_activity/fetal_samples/updated_gene_activity_code/fetal_final_umap_and_marker_plots.sh

echo ""
echo "Done. Review with 'git status' and 'git diff --cached', then:"
echo "  git add -A"
echo "  git commit -m 'Fix fetal/adult script swap in 05_gene_activity, fix dataset_name bug'"
echo "  git push"
