# PICRUSt2 functional prediction

This folder contains the original shell commands used to perform PICRUSt2 functional prediction separately for forearm and face skin microbiota samples in the Alhama de Aragón study.

## Scripts

- `01_picrust2_forearm.sh`: Functional prediction workflow for forearm samples.
- `02_picrust2_face.sh`: Functional prediction workflow for face samples.

## Requirements

- QIIME 2 in the `MetONTIIME_env` Conda environment.
- PICRUSt2 v2.6.2.
- The QIIME 2 input files `rep-seqs.qza` and `table.qza` generated during the taxonomic workflow.

## Before running

The commands, absolute paths, filenames and options are retained from the original analysis workflow. Check that the paths and Conda environments specified in the commands exist on your system.

For each anatomical site:

1. Run the first QIIME 2 export command from the corresponding `MetONTIIME_antebrazo` or `MetONTIIME_cara` directory, with `MetONTIIME_env` activated.
2. Copy `exported_rep_seqs/dna-sequences.fasta` to the corresponding PICRUSt2 working directory (`picrust2_antebrazo` or `Picrust2_cara`).
3. Run the PICRUSt2 commands from that working directory, with the indicated PICRUSt2 Conda environment activated.
4. For the feature-table export, return to the corresponding MetONTIIME directory and activate `MetONTIIME_env`.
5. Copy `table_exportada/feature-table.biom` to the PICRUSt2 working directory, reactivate the PICRUSt2 environment and run the remaining commands.

The scripts contain comments indicating when the working directory and Conda environment need to be changed. They do not automatically activate environments or copy files.

## Output

The workflow generates predicted EC and KO functional abundance tables and inferred MetaCyc pathway abundance tables, including their functional descriptions.

**Note:** PICRUSt2 generates predicted functional profiles; these are not direct measurements of microbial gene content or activity.
