#!/bin/bash


# PICRUSt2 functional prediction – FOREARM samples
# PICRUSt2 version: 2.6.2
#
# Original command lines, paths, filenames and options are retained.
# Follow the comments to change working directory and Conda environment.

# 1. Export representative sequences from QIIME 2
# Run from MetONTIIME_antebrazo with MetONTIIME_env activated.

qiime tools export \
  --input-path rep-seqs.qza \
  --output-path exported_rep_seqs

# Copy exported_rep_seqs/dna-sequences.fasta to picrust2_antebrazo.
# Deactivate MetONTIIME_env and activate picrust2_21062026.


# 2. Place ASVs in bacterial and archaeal reference trees

python /home/laura/miniconda3/envs/picrust2_21062026/bin/place_seqs.py -s dna-sequences.fasta -o bac_placed_seqs.tre -r bacteria --intermediate placement_working_bac

python /home/laura/miniconda3/envs/picrust2_22042025/bin/place_seqs.py -s dna-sequences.fasta -o arc_placed_seqs.tre -p 1 -r archaea --intermediate placement_working_arc


# 3. Predict 16S rRNA gene copy numbers and calculate NSTI

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i 16S -r bacteria -t bac_placed_seqs.tre -o bac_marker_nsti_predicted.tsv.gz -p 1 -n

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i 16S -r archaea -t arc_placed_seqs.tre -o arc_marker_nsti_predicted.tsv.gz -p 1 -n


# 4. Select the best domain for each ASV (bacteria vs archaea)

python /home/laura/miniconda3/envs/picrust2_21062026/bin/pick_best_domain.py \
                   -n1 bacteria \
                   -n2 archaea \
                   --tree_dom1 bac_placed_seqs.tre \
                   --tree_dom2 arc_placed_seqs.tre \
                   --tree_out_dom1 bac_reduced_placed_seqs.tre \
                   --tree_out_dom2 arc_reduced_placed_seqs.tre \
                   --nsti_table_dom1 bac_marker_nsti_predicted.tsv.gz \
                   --nsti_table_dom2 arc_marker_nsti_predicted.tsv.gz \
                   --nsti_table_out_dom1 bac_reduced_marker_nsti_predicted.tsv.gz \
                   --nsti_table_out_dom2 arc_reduced_marker_nsti_predicted.tsv.gz \
                   --nsti_table_out_combined combined_marker_nsti_predicted.tsv.gz


# 5. Predict EC and KO functions using Hidden-State Prediction

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i EC -r bacteria -t bac_reduced_placed_seqs.tre -o bac_EC_predicted.tsv.gz -p 1

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i KO -r bacteria -t bac_reduced_placed_seqs.tre -o bac_KO_predicted.tsv.gz -p 1

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i EC -r archaea -t arc_reduced_placed_seqs.tre -o arc_EC_predicted.tsv.gz -p 1

python /home/laura/miniconda3/envs/picrust2_21062026/bin/hsp.py -i KO -r archaea -t arc_reduced_placed_seqs.tre -o arc_KO_predicted.tsv.gz -p 1


# 6. Combine predictions across domains

python /home/laura/miniconda3/envs/picrust2_21062026/bin/combine_domains.py --table_dom1 bac_EC_predicted.tsv.gz --table_dom2 arc_EC_predicted.tsv.gz -o combined_EC_predicted.tsv.gz

python /home/laura/miniconda3/envs/picrust2_21062026/bin/combine_domains.py --table_dom1 bac_KO_predicted.tsv.gz --table_dom2 arc_KO_predicted.tsv.gz -o combined_KO_predicted.tsv.gz


# 7. Export the QIIME 2 feature table and predict EC and KO abundances
# Change to MetONTIIME_antebrazo and activate MetONTIIME_env.

qiime tools export \
  --input-path table.qza \
  --output-path table_exportada

# Copy table_exportada/feature-table.biom to picrust2_antebrazo.
# Deactivate MetONTIIME_env and activate picrust2_21062026.

python /home/laura/miniconda3/envs/picrust2_21062026/bin/metagenome_pipeline.py -i feature-table.biom \
                      -m combined_marker_nsti_predicted.tsv.gz \
                      -f combined_EC_predicted.tsv.gz \
                      -o EC_metagenome_out

python /home/laura/miniconda3/envs/picrust2_21062026/bin/metagenome_pipeline.py -i feature-table.biom \
                      -m combined_marker_nsti_predicted.tsv.gz \
                      -f combined_KO_predicted.tsv.gz \
                      -o KO_metagenome_out


# 8. Infer MetaCyc pathways

python /home/laura/miniconda3/envs/picrust2_21062026/bin/pathway_pipeline.py -i EC_metagenome_out/pred_metagenome_unstrat.tsv.gz \
                   -o pathways_out \
                   --intermediate pathways_working \
                   -p 1


# 9. Add descriptions to EC, KO and MetaCyc abundance tables

python /home/laura/miniconda3/envs/picrust2_21062026/bin/add_descriptions.py -i EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -m EC \
                   -o EC_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz

python /home/laura/miniconda3/envs/picrust2_21062026/bin/add_descriptions.py -i KO_metagenome_out/pred_metagenome_unstrat.tsv.gz -m KO \
                   -o KO_metagenome_out/pred_metagenome_unstrat_descrip.tsv.gz

python /home/laura/miniconda3/envs/picrust2_21062026/bin/add_descriptions.py -i pathways_out/path_abun_unstrat.tsv.gz -m METACYC \
                   -o pathways_out/path_abun_unstrat_descrip.tsv.gz
