python -u 01_scripts/fetch.py meta 'clinical.zip=https://pmc-oa-opendata.s3.amazonaws.com/PMC11717494.1/PATH-265-198-s001.zip' 'orion_git.json=https://api.github.com/repos/labsyspharm/orion-crc/git/trees/main?recursive=1' 'orion_supp.xml=https://pmc-oa-opendata.s3.amazonaws.com/?list-type=2&prefix=PMC10368530' 'codex_git.json=https://api.github.com/repos/nolanlab/NeighborhoodCoordination/git/trees/master?recursive=1'
python -u 01_scripts/fetch.py orion 3
python -u 01_scripts/orion_ranges.py
