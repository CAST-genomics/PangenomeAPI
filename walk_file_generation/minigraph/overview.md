
# HPRC Release 2 Minigraph Walk File Generation

## Overview

Walks file is a per-node tabix indexed metadata we used to add metadata - including assembly list, coordinates information, pclai data - to each minigraph node of a subgraph during the search of a region from the browser. This directory recorded the scripts and pipelines we used to generate these walks files.  

## Pipeline

Edit the walks_config.py to specify the path of each datasets, then run the following scripts to regenerate the walks file for HPRC Release 2 Minigraph:

```bash
# Run this command for every assemblies in HPRC release 2
minigraph -cx lr -t 16 <MINIGRAPH_REFERENCE_V2> <assembly.fa> <assembly_mapping.gaf>

# python walks_prepare_index.py <num_of_core_assigned>
python walks_prepare_index.py 8
PER_NODE_META_BY_ASM=$(python -c "import walks_config as c; print(c.PER_NODE_META_BY_ASM)")
sort -k2,2 -k3,3n "$PER_NODE_META_BY_ASM" | bgzip > "$PER_NODE_META_BY_ASM.sorted.gz"
tabix -0 -s2 -b3 -e4 "$PER_NODE_META_BY_ASM.sorted.gz"
PER_NODE_META_BY_NODE=$(python -c "import walks_config as c; print(c.PER_NODE_META_BY_NODE)")
sort -k2,2n "$PER_NODE_META_BY_NODE" | bgzip > "$PER_NODE_META_BY_NODE.sorted.gz"
tabix -s1 -b2 -e2 "$PER_NODE_META_BY_NODE.sorted.gz"

ALL_ASM_LIST=$(python -c "import walks_config as c; print(c.ALL_ASM_LIST)")
split -n l/20 -d --additional-suffix=.txt "$ALL_ASM_LIST" data/batches/asm_batch_
cd data/batch
# depending on how many batches you splitted into, run this for each one of them:
python walks_batch.py data/batches/asm_batch_XX.txt

# python walks_generate.py <num_of_core_assigned>
python walks_generate.py 16
WALK_FINAL=$(python -c "import walks_config as c; print(c.WALK_FINAL)")
sort -k2,2n "$WALK_FINAL" | bgzip > "$WALK_FINAL.sorted.gz"
tabix -s1 -b2 -e2 "$WALK_FINAL.sorted.gz"
```
