#!/bin/bash
set -e
python -u 01_scripts/fetch.py meta \
'ebi_files.json=https://www.ebi.ac.uk/biostudies/files/S-BIAD1407/CRC_files.json' \
'ebi_info.json=https://www.ebi.ac.uk/biostudies/api/v1/studies/S-BIAD1407/info' \
'pathdb.json=https://pathdb.cancerimagingarchive.net/system/files/collectionmetadata/202401/cohort_builder_01-27-2024.json' \
'imc.csv=https://raw.githubusercontent.com/BiomedicalMachineLearning/CRC_Spatial_Landscape/main/Data/samples.csv' \
'codex.xlsx=https://raw.githubusercontent.com/BiomedicalMachineLearning/CRC_Spatial_Landscape/main/Data/CODEX_validation/CRC_TMAs_patient_annotations.xlsx' \
'paper.json=https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:39788558&format=json' \
'mend.json=https://data.mendeley.com/public-api/datasets/9z48yfzr63/files?folder_id=root&version=1' \
'orion_meta.xml=https://lin-2023-orion-crc.s3.amazonaws.com/?list-type=2&delimiter=/' \
'tss.html=https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tissue-source-site-codes'
python -u 01_scripts/fetch.py meta 'codexfiles.json=https://data.mendeley.com/public-api/datasets/mpjzbtfgfr/files?folder_id=root&version=1'
