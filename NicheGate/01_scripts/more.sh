#!/bin/bash
python -u 01_scripts/extend.py path
python -u 01_scripts/fetch.py meta 'clinical.xml=https://pmc-oa-opendata.s3.amazonaws.com/PMC11717494.1/PMC11717494.1.xml' 'clinical_files.xml=https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC11717494' 'tss.html=https://gdc.cancer.gov/resources-tcga-users/tcga-code-tables/tissue-source-site-codes' 'orion_git.json=https://api.github.com/repos/labsyspharm/orion-crc/git/trees/main?recursive=1'
python -u 01_scripts/extend.py codex
